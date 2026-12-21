"""External ordering for large reconciliation inputs."""

from heapq import merge
from itertools import islice
from os import environ
from pickle import HIGHEST_PROTOCOL, dump, load
from resource import RLIM_INFINITY, RLIMIT_NOFILE, getrlimit


def _merge_fan_in():
    """Reserve descriptors and memory for the sweep while avoiding extra merge passes."""
    allocation = environ.get("SLURM_MEM_PER_NODE", "")
    # A stream holds a 1 MiB input buffer and up to 256 decoded records.
    # Reserve 64 MiB per stream to leave space for the sweep and output buffers.
    memory_limit = max(24, int(allocation) // 64) if allocation.isdecimal() else 24
    descriptor_limit, _ = getrlimit(RLIMIT_NOFILE)
    available = 768 if descriptor_limit == RLIM_INFINITY else max(2, descriptor_limit - 64)
    return min(768, memory_limit, available)


class SortedRuns:
    """Sort bounded batches and merge them with a bounded file fan-in."""

    def __init__(self, directory, key, *, batch_size=500_000, fan_in=None):
        directory.mkdir()
        self.directory = directory
        self.key = key
        self.batch_size = batch_size
        self.fan_in = _merge_fan_in() if fan_in is None else fan_in
        self.pending = []
        self.paths = []
        self.next_path = 0

    def add(self, row):
        self.pending.append(row)
        if len(self.pending) == self.batch_size:
            self._flush()

    def _write(self, rows):
        path = self.directory / f"{self.next_path}.pkl"
        self.next_path += 1
        # Each small batch has its own pickle memo. The merge retains at
        # most one of these batches per input file.
        rows = iter(rows)
        with path.open("wb", buffering=1024 * 1024) as stream:
            while batch := tuple(islice(rows, 256)):
                dump(batch, stream, protocol=HIGHEST_PROTOCOL)
        return path

    @staticmethod
    def _read(path):
        with path.open("rb", buffering=1024 * 1024) as stream:
            while stream.peek(1):
                yield from load(stream)

    def _flush(self):
        if self.pending:
            self.pending.sort(key=self.key)
            self.paths.append(self._write(self.pending))
            self.pending.clear()

    def _merge(self, paths):
        yield from merge(*(self._read(path) for path in paths), key=self.key)

    def rows(self):
        """Consume the sorted data once. The surrounding scratch directory owns failures."""
        if not self.paths:
            self.pending.sort(key=self.key)
            yield from self.pending
            self.pending.clear()
            return

        self._flush()
        paths = self.paths
        while len(paths) > self.fan_in:
            merged = []
            for i in range(0, len(paths), self.fan_in):
                group = paths[i:i + self.fan_in]
                if len(group) == 1:
                    merged.append(group[0])
                    continue
                merged.append(self._write(self._merge(group)))
                for path in group:
                    path.unlink()
            paths = merged
        yield from self._merge(paths)
        for path in paths:
            path.unlink()
        self.paths.clear()
