"""Publish a multi-child reconciliation for the standard downward finalizer."""

from __future__ import annotations

import csv
import json
from collections import Counter
from contextlib import ExitStack
from functools import partial
from itertools import pairwise
from operator import attrgetter
from os import environ
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from . import __version__
from .block_inputs import stable_id
from .checkpoints import CheckpointTable, checkpoint_table, read_checkpoint_manifest
from .io import (
    PROJECTION_UNMAPPED_TABLE,
    iter_edge_mapping_runs,
    write_leaf_occurrences,
    write_unmapped_edge_evidence,
)
from .models import NodeBlock, NodeBlockOccurrence, UnmappedEdgeEvidence
from .polytomy import _block_components, _groups, _spilled_groups, _validated_runs
from .projection import ProjectionIssue
from .reconcile import (
    ParentBlock,
    ParentGap,
    ReconcileConfig,
    ReconciledOccurrence,
    summarize_local_evidence,
)
from .runner import (
    CHECKPOINT_SCHEMA_VERSION,
    _can_reuse,
    _link_edge_table,
    _parameters,
    _write_checkpoint_files,
)
from .tree import incoming_edges
from .utils import WrittenDigest, hashed_text_writer, log_memory_phase

TABLES = {
    "blocks.tsv": NodeBlock, "local_evidence.tsv": NodeBlock, "node_occurrences.tsv": NodeBlockOccurrence,
    "parent_blocks.tsv": ParentBlock, "parent_gaps.tsv": ParentGap, "ancestry_links.tsv": ReconciledOccurrence,
    "projection_issues.tsv": ProjectionIssue,
}


def _open_table(stack, path, row_type):
    handle, digest = stack.enter_context(hashed_text_writer(path))
    fields = tuple(row_type.__dataclass_fields__)
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(fields)
    values = attrgetter(*fields)
    return (lambda row: writer.writerow(row if isinstance(row, tuple) else values(row))), digest


def _publish_table(source, digest, dest):
    _link_edge_table(source, dest)
    return digest


def _recovered_unmapped_table(directory, metadata, projection_digest):
    if not (directory / "COMPLETE").is_file():
        raise ValueError(f"Incomplete recovered projection evidence: {directory}")
    receipt = json.loads((directory / "receipt.json").read_text())
    source_digest = metadata["output_checksums"].get("extraction.json")
    if (source_digest is None or receipt["projection_manifest_sha256"] != projection_digest
            or receipt["extraction_sha256"] != source_digest):
        raise ValueError(f"Recovered evidence belongs to a different projection: {directory}")
    return CheckpointTable(directory / PROJECTION_UNMAPPED_TABLE, receipt["table_sha256"])


def _read_edges(output, step, identity, inputs, work):
    tables, copies = {}, {}
    recovery = environ.get("TREE_SYNTENY_RECOVERED_UNMAPPED")
    for label, child in incoming_edges(step.child_ids):
        package = output / "nodes" / child
        manifest, digest = read_checkpoint_manifest(package)
        if manifest["run_identity"] != identity or digest != inputs[child]:
            raise ValueError(f"Wrong checkpoint identity for {child}")
        if manifest.get("kind") == "leaf":
            if manifest["parent_node"] != step.node_id:
                raise ValueError(f"Terminal edge for {child} has the wrong ancestor")
            table = checkpoint_table(package, manifest, "parent_edge_runs.tsv")
        else:
            projection = output / "projections" / child
            metadata, projection_digest = read_checkpoint_manifest(projection)
            if (metadata["run_identity"] != identity
                    or metadata["parameters"] != {"child_manifest": digest, "parent": step.node_id}):
                raise ValueError(f"Projection for {child} has the wrong dependency or ancestor")
            table = checkpoint_table(projection, metadata, "runs.tsv")
            name = f"{label}_unmapped_edge_evidence.tsv"
            evidence = checkpoint_table(projection, metadata, PROJECTION_UNMAPPED_TABLE, required=False)
            if evidence is None and recovery:
                evidence = _recovered_unmapped_table(
                    Path(recovery) / child, metadata, projection_digest,
                )
            if evidence is not None:
                evidence.verify()
                copies[name] = evidence.path
            else:
                with checkpoint_table(projection, metadata, "extraction.json").open_text() as handle:
                    unmapped = json.load(handle)["unmapped"]
                write_unmapped_edge_evidence(
                    work / name, (UnmappedEdgeEvidence(**row) for row in unmapped),
                )
                copies[name] = work / name
        tables[child] = table
        copies[f"{label}_edge_runs.tsv"] = table.path
    return tables, copies


def _write_block(node, labels, group, index, emit):
    name = f"POLY{index:08d}"
    chrom, lo, hi = group[0].chrom, group[0].start, group[-1].end
    local = []
    for atom in group:
        count = len(atom.blocks)
        if count:
            classification, status = ("shared_consistent" if count > 1 else "single_child"), "unique"
        else:
            status = "ambiguous" if atom.conflicts else "unaligned"
            classification = status
        row = NodeBlock(name, node, chrom, atom.start, atom.end, classification, status)
        if local and local[-1].end == row.start and (local[-1].classification, local[-1].mapping_status) == (classification, status):
            row = NodeBlock(name, node, chrom, local.pop().start, row.end, classification, status)
        local.append(row)
    if len(local) == 1:
        classification, status = local[0].classification, local[0].mapping_status
    else:
        classification, status = summarize_local_evidence(local)
    for row in local:
        emit["local_evidence.tsv"](row)
    emit["blocks.tsv"](NodeBlock(name, node, chrom, lo, hi, classification, status))
    for first, second in pairwise(group):
        if first.end < second.start:
            emit["parent_gaps.tsv"](ParentGap(name, node, chrom, first.end, second.start))
    represented, copies = set(), set()
    count = 0
    for run, reasons, start, end, child_start, child_end in _block_components(group):
        child, source, occ, copy, species = (run.child_node, run.child_block_id, run.child_occurrence_id,
                                             run.copy_id, run.species)
        source_id = run.source_block_id or source
        if reasons:
            if reasons != ("unaligned",):
                emit["projection_issues.tsv"](ProjectionIssue(
                    child, source_id, occ, copy, species, chrom, start, end, "polytomy_conflict",
                ))
            continue
        occurrence = stable_id("POLYO-", (name, child, source, occ, start, end, child_start, child_end))
        emit["node_occurrences.tsv"]((name, node, chrom, start, end, occurrence, copy, "unique", source))
        emit["ancestry_links.tsv"]((
            name, occurrence, species, run.chrom, child_start, child_end, run.strand, copy,
            "unique", node, chrom, start, end, "full" if (start, end) == (lo, hi) else "partial",
            run.source_anchor_id, labels[child], child, source, occ, source_id,
        ))
        represented.add(species)
        copies.add((child, copy))
        count += 1
    emit["parent_blocks.tsv"](ParentBlock(name, node, chrom, lo, hi, classification, "", "",
                                         len(represented), count, len(copies), status, len(group)))
    return classification, hi - lo


def reconcile_checkpoint(output, step, plan, config, identity):
    path = output / "nodes" / step.node_id
    inputs = {child: read_checkpoint_manifest(output / "nodes" / child)[1] for child in step.child_ids}
    parameters = _parameters(config, plan, identity)
    if _can_reuse(path, parameters, inputs, identity):
        return
    labels = {child: label for label, child in incoming_edges(step.child_ids)}
    shared = ReconcileConfig(min_block_length=1, block_aware=True, block_gap_policy=config.block_gap_policy,
                             max_merge_gap=config.max_merge_gap, max_child_gap=config.max_child_gap)
    with TemporaryDirectory(prefix=".polytomy-", dir=output) as scratch:
        work = Path(scratch)
        tables, copies = _read_edges(output, step, identity, inputs, work)
        child_runs = {child: (run.to_parent_mapped_run() for run in iter_edge_mapping_runs(table))
                      for child, table in tables.items()}
        backend = environ.get("TREE_SYNTENY_POLYTOMY_BACKEND", "memory")
        classes, bases, rejections = Counter(), Counter(), Counter()
        with ExitStack() as stack:
            outputs = {name: _open_table(stack, work / name, row_type) for name, row_type in TABLES.items()}
            emit = {name: emit_row for name, (emit_row, _) in outputs.items()}

            def reject(reason):
                rejections[reason] += 1

            if backend == "spill":
                groups, warnings = _spilled_groups(child_runs, step.node_id, shared, reject, work, summarize=True)
            elif backend == "memory":
                records, warnings = _validated_runs(child_runs, step.node_id)
                log_memory_phase("reconciliation",
                                 f"{step.node_id}: {len(records):,} exact components across {len(labels)} children")
                groups = _groups(records, shared, reject, summarize=True)
                del records
            else:
                raise ValueError(f"unknown polytomy reconciliation backend: {backend!r}")
            for index, group in enumerate(groups, 1):
                classification, length = _write_block(step.node_id, labels, group, index, emit)
                classes[classification] += 1
                bases[classification] += length
        sample_warnings = []
        warning_count = 0
        for warning_count, warning in enumerate(warnings, 1):
            if warning_count <= 100:
                sample_warnings.append(warning)
        log_memory_phase("reconciliation", f"{step.node_id}: publishing {sum(classes.values()):,} blocks")
        summary = {"version": __version__, "blocks": sum(classes.values()), "compact_ancestry": True,
                   "node_statistics": {"classification_counts": dict(classes), "classification_bp": dict(bases),
                                       "merge_rejection_counts": dict(rejections)}}
        (work / "summary.json").write_text(json.dumps(summary) + "\n", encoding="utf-8")
        copies.update({file.name: file for file in work.iterdir() if file.is_file()})
        copies["final_parent_blocks.tsv"] = work / "parent_blocks.tsv"
        digests = {work / name: WrittenDigest(digest.hexdigest()) for name, (_, digest) in outputs.items()}
        writers = {name: partial(_publish_table, source, digests.get(source)) for name, source in copies.items()}
        writers["leaf_occurrences.tsv"] = lambda dest: write_leaf_occurrences(dest, ())
        started = perf_counter()
        _write_checkpoint_files(path, writers, {
            "schema_version": CHECKPOINT_SCHEMA_VERSION, "version": __version__, "node_id": step.node_id,
            "hal_genome": step.hal_genome, "children": list(step.child_ids), "run_identity": identity,
            "tree_sha256": plan.tree_sha256, "node_map_sha256": plan.node_map_sha256,
            "parameters": parameters, "input_checkpoint_checksums": inputs, "output_mode": "compact",
            "warnings": sample_warnings, "warning_count": warning_count, "polytomy": True,
        })
        log_memory_phase("reconciliation", f"{step.node_id}: published checkpoint", started=started)
