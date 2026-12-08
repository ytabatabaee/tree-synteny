"""Private, restartable checkpoints for compact downward finalization."""

from __future__ import annotations

import json
import os
import sqlite3
from contextlib import closing, contextmanager
from hashlib import sha256

from .checkpoints import checkpoint_table, read_checkpoint_manifest
from .utils import log_memory_phase

STAGE_FORMAT = 1


def stage_root(output, identity, inputs):
    # The manifest hashes identify the expected bytes. File identities prevent
    # using private checkpoints after an input was edited in place or replaced.
    stamps = {}
    for node, tables in inputs.items():
        for name, table in tables.items():
            stat = table.path.stat()
            stamps[node, name] = stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns
    key = {"format": STAGE_FORMAT, "identity": identity,
           "files": [(node, name, stamp) for (node, name), stamp in sorted(stamps.items())]}
    digest = sha256(json.dumps(key, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    return output / ".downward-stages" / digest


def phase_tables(directory, name, writers):
    """Publish an immutable phase or reopen its verified table descriptors."""
    from .runner import _write_checkpoint_files

    phase = directory / name
    identity = {"stage_format": STAGE_FORMAT, "stage": name}
    if not (phase / "COMPLETE").is_file():
        _write_checkpoint_files(phase, writers, identity)
    else:
        log_memory_phase("finalization", f"reusing {name} checkpoint")
    manifest, _ = read_checkpoint_manifest(phase)
    if any(manifest.get(key) != value for key, value in identity.items()):
        raise ValueError(f"Incompatible finalization stage: {phase}")
    return {file: checkpoint_table(phase, manifest, file) for file in writers}


def tune_sqlite(connection, *, durable=False):
    connection.execute(f"PRAGMA journal_mode={'DELETE' if durable else 'OFF'}")
    connection.execute(f"PRAGMA synchronous={'FULL' if durable else 'OFF'}")
    connection.execute("PRAGMA cache_size=-65536")
    connection.execute("PRAGMA temp_store=FILE")


@contextmanager
def publish_database(path):
    """Keep a SQLite phase invisible until its builder commits and closes it."""
    temporary = path.with_name(f".{path.name}.partial")
    temporary.unlink(missing_ok=True)
    try:
        with closing(sqlite3.connect(temporary)) as connection:
            tune_sqlite(connection)
            yield connection
            connection.commit()
        # Private construction can use journal=OFF. Flush the finished file
        # before exposing it to a subsequent invocation.
        with temporary.open("rb+") as handle:
            os.fsync(handle.fileno())
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
