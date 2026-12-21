"""Losslessly compress saved edge mappings while preserving checkpoint identities."""

from collections import defaultdict
from contextlib import nullcontext
from hashlib import sha256
from os import O_RDONLY, close, fsync
from os import open as open_fd
from pathlib import Path
from stat import S_IMODE
from tempfile import NamedTemporaryFile

from .checkpoints import (
    POLYTOMY_AUDIT_FILES,
    CheckpointError,
    checkpoint_checksum,
    checkpoint_table,
    compressed_path,
    optional_polytomy_audit,
    read_checkpoint_manifest,
)
from .utils import gzip_writer


def _edge_table(name):
    return name == "runs.tsv" or name == "parent_edge_runs.tsv" or name.endswith("_edge_runs.tsv")


def _saved_tables(roots):
    seen = set()
    for root in roots:
        for scope in ("nodes", "projections", "downward", "final"):
            directory = root / scope
            if directory.is_symlink():
                continue
            for filename in directory.rglob("manifest.json"):
                folder = filename.parent
                if filename in seen or not (folder / "COMPLETE").is_file():
                    continue
                seen.add(filename)
                manifest, _ = read_checkpoint_manifest(folder)
                for name, digest in manifest["output_checksums"].items():
                    relative = Path(name)
                    if relative.is_absolute() or ".." in relative.parts or not _edge_table(relative.name):
                        continue
                    path = folder / relative
                    if path.is_file() and not path.is_symlink():
                        yield path, digest


def _stamp(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_nlink


def _write_compressed(source, saved_digest, destination):
    digest = sha256()
    with source.open("rb") as stream, gzip_writer(destination) as compressed:
        while data := stream.read(1024 * 1024):
            digest.update(data)
            compressed.write(data)
    if digest.hexdigest() != saved_digest or checkpoint_checksum(destination) != saved_digest:
        raise CheckpointError(f"checksum mismatch while compressing {source}")
    with destination.open("rb") as stream:
        fsync(stream.fileno())


def _compress_group(paths, digest, stamp):
    source = paths[0]
    if any(_stamp(path) != stamp for path in paths):
        raise CheckpointError(f"edge mappings changed during compaction: {source}")
    destinations = [compressed_path(path) for path in paths]
    existing = [path for path in destinations if path.exists()]
    if existing:
        if any(path.is_symlink() or checkpoint_checksum(path) != digest for path in existing):
            raise CheckpointError(f"compressed checkpoint conflicts with saved mapping: {source}")
        compressed = existing[0]
    else:
        with NamedTemporaryFile(dir=source.parent, prefix=".edge-", suffix=".gz", delete=False) as temporary:
            staged = Path(temporary.name)
        try:
            _write_compressed(source, digest, staged)
            if staged.stat().st_size >= stamp[2]:
                return None
            staged.chmod(S_IMODE(source.stat().st_mode))
            compressed = destinations[0]
            compressed.hardlink_to(staged)
        finally:
            staged.unlink(missing_ok=True)

    for target in destinations:
        if not target.exists():
            target.hardlink_to(compressed)
    for directory in {target.parent for target in destinations}:
        descriptor = open_fd(directory, O_RDONLY)
        try:
            fsync(descriptor)
        finally:
            close(descriptor)
    if any(_stamp(path) != stamp for path in paths):
        raise CheckpointError(f"edge mappings changed before removing redundant files: {source}")
    saved = {}
    for target in destinations:
        info = target.stat()
        saved[info.st_dev, info.st_ino] = info.st_size
    for path in paths:
        path.unlink()
    return sum(saved.values())


def compress_saved_mappings(directories, *, apply=False):
    """Compress completed, idle run directories and report physical file savings."""
    roots = tuple(dict.fromkeys(Path(directory).resolve() for directory in directories))
    for root in roots:
        if not any((root / scope).is_dir() for scope in ("nodes", "projections", "downward", "final")):
            raise ValueError(f"no checkpoint directories found in {root}")
    inodes = defaultdict(dict)
    for path, digest in _saved_tables(roots):
        stamp = _stamp(path)
        inodes[stamp][path] = digest
    summary = {"directories": list(map(str, roots)), "applied": apply, "eligible_tables": 0,
               "eligible_bytes": 0, "skipped_shared_tables": 0, "skipped_shared_bytes": 0,
               "compressed_tables": 0, "old_bytes": 0, "new_bytes": 0}
    for stamp, group in inodes.items():
        _, _, size, _, links = stamp
        if links != len(group):
            summary["skipped_shared_tables"] += len(group)
            summary["skipped_shared_bytes"] += size
            continue
        summary["eligible_tables"] += len(group)
        summary["eligible_bytes"] += size
        if not apply:
            continue
        digests = set(group.values())
        if len(digests) != 1:
            raise CheckpointError(f"conflicting checkpoint checksums for {next(iter(group))}")
        if (new_size := _compress_group(list(group), digests.pop(), stamp)) is not None:
            summary["compressed_tables"] += len(group)
            summary["old_bytes"] += size
            summary["new_bytes"] += new_size
    summary["saved_bytes"] = summary["old_bytes"] - summary["new_bytes"]
    return summary


def prune_saved_polytomy_audits(directories, *, apply=False):
    """Remove optional legacy reports while retaining original manifest identities."""
    from .workflow import _lock

    roots = tuple(dict.fromkeys(Path(directory).resolve() for directory in directories))
    files = []
    for root in roots:
        nodes = root / "nodes"
        if nodes.is_symlink() or not nodes.is_dir():
            raise ValueError(f"no local node checkpoints found in {root}")
        for node in sorted(nodes.iterdir()):
            if node.is_symlink() or not (node / "COMPLETE").is_file():
                continue
            candidates = [node / name for name in POLYTOMY_AUDIT_FILES if (node / name).is_file()]
            if not candidates:
                continue
            with (_lock(root / ".locks" / f"reconcile-{node.name}.lock") if apply else nullcontext()):
                manifest, _ = read_checkpoint_manifest(node)
                reports = [path for path in candidates if not path.is_symlink() and path.is_file()
                           and optional_polytomy_audit(manifest, path.name)
                           and path.name in manifest["output_checksums"]]
                if not reports:
                    continue
                for name in ("blocks.tsv", "local_evidence.tsv", "node_occurrences.tsv",
                             "ancestry_links.tsv", "projection_issues.tsv"):
                    checkpoint_table(node, manifest, name)
                for path in reports:
                    info = path.stat()
                    if apply:
                        path.unlink()
                    files.append({"path": str(path), "bytes": info.st_size,
                                  "unshared_bytes": info.st_size if info.st_nlink == 1 else 0})
    return {"applied": apply, "files": files, "logical_bytes": sum(row["bytes"] for row in files),
            "unshared_bytes": sum(row["unshared_bytes"] for row in files)}
