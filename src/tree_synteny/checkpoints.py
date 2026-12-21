"""Verify immutable checkpoint inputs while streaming their contents."""

from __future__ import annotations

import json
from contextlib import contextmanager
from dataclasses import dataclass, field
from gzip import GzipFile
from gzip import open as gzip_open
from hashlib import sha256
from io import BufferedReader, RawIOBase, TextIOWrapper
from os import fstat
from pathlib import Path

from .utils import sha256_file

POLYTOMY_AUDIT_FILES = ("polytomy_children.jsonl", "polytomy_boundaries.jsonl")


def optional_polytomy_audit(manifest, name):
    """Historical reports that can be retired without changing checkpoint identity."""
    return manifest.get("polytomy") is True and name in POLYTOMY_AUDIT_FILES


class CheckpointError(RuntimeError):
    """Raised for stale, incomplete, or invalid checkpoint packages."""


def read_checkpoint_manifest(path):
    if not (path / "COMPLETE").exists():
        raise CheckpointError(f"incomplete checkpoint: {path}")
    raw = (path / "manifest.json").read_bytes()
    manifest = json.loads(raw)
    if (not isinstance(manifest, dict) or not isinstance(manifest.get("output_checksums"), dict)
            or not manifest["output_checksums"]):
        raise CheckpointError(f"missing output checksums in {path / 'manifest.json'}")
    return manifest, sha256(raw).hexdigest()


def _file_stamp(stream):
    stat = fstat(stream.fileno())
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns


class _ChecksumStream(RawIOBase):
    def __init__(self, source):
        self.source = source
        self.digest = sha256()
        self.eof = False

    def readable(self):
        return True

    def readinto(self, buffer):
        count = self.source.readinto(buffer)
        if count:
            self.digest.update(memoryview(buffer)[:count])
        else:
            self.eof = True
        return count


@dataclass(slots=True)
class CheckpointTable:
    path: Path
    checksum: str
    _verified_stamp: tuple | None = field(default=None, init=False)

    def verify(self):
        """Verify a required input on resume when its rows will not be read."""
        if self.path.suffix == ".gz":
            with self.open_binary() as stream:
                while stream.read(1024 * 1024):
                    pass
        else:
            self._compare(sha256_file(self.path))

    def _compare(self, checksum):
        if checksum != self.checksum:
            raise CheckpointError(f"checksum mismatch for {self.path}")

    def open_text(self):
        return self._open_checked(text=True)

    def open_binary(self):
        return self._open_checked(text=False)

    @contextmanager
    def _open_checked(self, *, text):
        with self.path.open("rb", buffering=0) as raw:
            if self.path.suffix == ".gz":
                with GzipFile(fileobj=raw, mode="rb") as decoded:
                    yield from self._open_stream(raw, decoded, text=text)
            else:
                yield from self._open_stream(raw, raw, text=text)

    def _open_stream(self, raw, decoded, *, text):
        stamp = _file_stamp(raw)
        if self._verified_stamp is not None and stamp != self._verified_stamp:
            raise CheckpointError(f"checkpoint input changed between reads: {self.path}")
        checked = _ChecksumStream(decoded) if self._verified_stamp is None else None
        buffer = BufferedReader(checked or decoded)
        with (TextIOWrapper(buffer, encoding="utf-8", newline="") if text else buffer) as stream:
            yield stream
            if checked is not None and not checked.eof:
                while stream.read(1024 * 1024):
                    pass
            if stamp != _file_stamp(raw):
                raise CheckpointError(f"checkpoint input changed while reading: {self.path}")
            if checked is not None:
                self._compare(checked.digest.hexdigest())
                self._verified_stamp = stamp


def compressed_path(path):
    return path.with_suffix(path.suffix + ".gz")


def checkpoint_output_path(directory, name):
    """Resolve a logical output to its plain or losslessly compressed file."""
    plain = directory / name
    if plain.suffix == ".tsv" and not plain.exists():
        compressed = compressed_path(plain)
        if compressed.is_file():
            return compressed
    return plain


def checkpoint_checksum(path):
    if path.suffix != ".gz":
        return sha256_file(path)
    digest = sha256()
    with gzip_open(path, "rb") as stream:
        while data := stream.read(1024 * 1024):
            digest.update(data)
    return digest.hexdigest()


def checkpoint_table(path, manifest, name, *, required=True):
    expected = manifest["output_checksums"].get(name)
    physical = checkpoint_output_path(path, name)
    if expected is not None:
        if not physical.is_file():
            raise CheckpointError(f"checkpoint output is missing: {physical}")
        return CheckpointTable(physical, expected)
    if required or physical.exists():
        raise CheckpointError(f"missing checkpoint checksum for {path / name}")
    return None


def open_table(path):
    if isinstance(path, CheckpointTable):
        return path.open_text()
    path = Path(path)
    if path.suffix == ".gz":
        return gzip_open(path, "rt", newline="", encoding="utf-8")
    return path.open(newline="", encoding="utf-8")
