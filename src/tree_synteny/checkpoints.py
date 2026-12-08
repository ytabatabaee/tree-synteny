"""Verify immutable checkpoint inputs while streaming their contents."""

from __future__ import annotations

import json
from contextlib import contextmanager
from dataclasses import dataclass, field
from hashlib import sha256
from io import BufferedReader, RawIOBase, TextIOWrapper
from os import fstat
from pathlib import Path

from .utils import sha256_file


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
            stamp = _file_stamp(raw)
            if self._verified_stamp is not None and stamp != self._verified_stamp:
                raise CheckpointError(f"checkpoint input changed between reads: {self.path}")
            checked = _ChecksumStream(raw) if self._verified_stamp is None else None
            buffer = BufferedReader(checked or raw)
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


def checkpoint_table(path, manifest, name, *, required=True):
    expected = manifest["output_checksums"].get(name)
    if expected is not None:
        if not (path / name).is_file():
            raise CheckpointError(f"checkpoint output is missing: {path / name}")
        return CheckpointTable(path / name, expected)
    if required or (path / name).exists():
        raise CheckpointError(f"missing checkpoint checksum for {path / name}")
    return None


def open_table(path):
    if isinstance(path, CheckpointTable):
        return path.open_text()
    return Path(path).open(newline="", encoding="utf-8")
