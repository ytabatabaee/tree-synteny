"""Small deterministic utility helpers."""

from __future__ import annotations

import os
import resource
import sys
from contextlib import contextmanager
from gzip import GzipFile
from hashlib import sha256
from io import BufferedWriter, FileIO, RawIOBase, TextIOWrapper
from pathlib import Path
from time import perf_counter


def log_memory_phase(stage: str, phase: str, *, started: float | None = None, children: bool = False) -> None:
    if not os.environ.get("TREE_SYNTENY_MEMORY_LOG"):
        return
    scale = 2**30 if sys.platform == "darwin" else 2**20
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / scale
    message = f"{stage} | {phase} | peak RSS {peak:.2f} GiB"
    if started is not None:
        message += f" | wall {perf_counter() - started:.2f}s"
    if children:
        peak_child = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / scale
        message += f" | child process peak RSS {peak_child:.2f} GiB"
    if (status := Path("/proc/self/status")).is_file():
        for line in status.read_text().splitlines():
            if line.startswith("VmRSS:"):
                message += f" | RSS {int(line.split()[1])/2**20:.2f} GiB"
                break
    print(message, file=sys.stderr, flush=True)


def sha256_file(path: str | Path, chunk_size: int = 1024 * 1024) -> str:
    """Return a streaming SHA-256 digest for a file."""
    digest = sha256()
    with Path(path).open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


class _DigestFile(FileIO):
    def __init__(self, path):
        super().__init__(path, "w")
        self.digest = sha256()

    def write(self, data):
        written = super().write(data)
        self.digest.update(memoryview(data)[:written])
        return written


class WrittenDigest(str):
    """SHA-256 of the completed file returned by a checkpoint writer."""


@contextmanager
def hashed_binary_writer(path):
    """Hash a binary checkpoint as its bytes are written."""
    with _DigestFile(path) as raw, BufferedWriter(raw) as stream:
        yield stream, raw.digest


@contextmanager
def gzip_writer(path):
    """Write a reproducible gzip file with an emphasis on throughput."""
    with Path(path).open("wb") as raw, GzipFile(filename="", mode="wb", fileobj=raw,
                                               compresslevel=1, mtime=0) as compressed:
        yield compressed


class _LogicalDigestWriter(RawIOBase):
    def __init__(self, stream):
        self.stream = stream
        self.digest = sha256()

    def writable(self):
        return True

    def write(self, data):
        written = self.stream.write(data)
        self.digest.update(memoryview(data)[:written])
        return written


@contextmanager
def hashed_text_writer(path):
    """Hash the UTF-8 bytes written by the buffered text stream."""
    if Path(path).suffix == ".gz":
        with (
            gzip_writer(path) as compressed,
            _LogicalDigestWriter(compressed) as raw,
            TextIOWrapper(BufferedWriter(raw), encoding="utf-8", newline="") as text,
        ):
            yield text, raw.digest
        return
    with (
        _DigestFile(path) as raw,
        TextIOWrapper(BufferedWriter(raw), encoding="utf-8", newline="") as text,
    ):
        yield text, raw.digest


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
