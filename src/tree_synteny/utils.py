"""Small deterministic utility helpers."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path


def sha256_file(path: str | Path, chunk_size: int = 1024 * 1024) -> str:
    """Return a streaming SHA-256 digest for a file."""
    digest = sha256()
    with Path(path).open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def compose_strands(first: str, second: str) -> str:
    """Compose two relative orientations."""
    if first not in {"+", "-"} or second not in {"+", "-"}:
        raise ValueError("strands must be '+' or '-'")
    return "+" if first == second else "-"


def effective_status(*statuses: str) -> str:
    """Combine uncertainty inherited along a projection path."""
    for status in ("ambiguous", "unaligned", "duplicated"):
        if status in statuses:
            return status
    return "unique"


def compatible_copies(first: str, second: str) -> bool:
    """An unknown label can compete with a known copy without becoming that copy."""
    return not first or not second or first == second


def unresolved_mapping(run) -> bool:
    """A mapping hypothesis cannot establish a biological occurrence or a cut."""
    return bool(run.hypothesis_id and run.status != "unique" and not inherited_copy_tracks(run))


def inherited_copy_tracks(run) -> bool:
    return (run.status == "duplicated" and run.inherited_barrier_status == "duplicated"
            and run.raw_mapping_outcome == "unique"
            and run.current_edge_barrier_status not in {"ambiguous", "duplicated"})


def accepted_mapping(run) -> bool:
    return (run.status in {"unique", "duplicated"} and not unresolved_mapping(run)
            and run.inherited_barrier_status not in {"ambiguous", "unaligned"}
            and run.current_edge_barrier_status not in {"ambiguous", "unaligned"}
            and (run.status != "duplicated" or bool(run.copy_id) or inherited_copy_tracks(run)))


def project_interval(start, end, source_start, source_end, target_start, strand):
    """Project an interval (or cut) contained in one exact alignment component."""
    if strand == "+":
        return target_start + start - source_start, target_start + end - source_start
    return target_start + source_end - end, target_start + source_end - start
