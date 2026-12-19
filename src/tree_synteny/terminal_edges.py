"""Generate direct leaf-edge block candidates with native HAL and Kent tools."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path
from time import perf_counter

from .extract import ExtractionError, build_halsynteny_command
from .hal import _parse_sequence_lengths
from .utils import log_memory_phase, sha256_file

CHAIN_TOOLS = (
    "halStats", "hal2fasta", "halLiftover", "faToTwoBit", "twoBitInfo",
    "pslPosTarget", "axtChain", "chainSort", "chainNet", "netSyntenic",
)


class Commands:
    def __init__(self, directory: Path, tools: dict[str, str], *,
                 log="commands.jsonl", lock_fd=None) -> None:
        self.directory = directory
        self.tools = tools
        self.log = log
        self.pass_fds = () if lock_fd is None else (lock_fd,)

    def command(self, tool, args):
        return [self.tools[tool], *map(str, args)]

    def run(self, tool, *args, stdout="stdout.log"):
        command = self.command(tool, args)
        with (self.directory / self.log).open("a") as handle:
            handle.write(json.dumps(command) + "\n")
        mode = "a" if stdout == "stdout.log" else "w"
        with ((self.directory / stdout).open(mode) as output,
              (self.directory / "stderr.log").open("a") as errors):
            result = subprocess.run(command, check=False, cwd=self.directory,
                                    stdout=output, stderr=errors, pass_fds=self.pass_fds)
        if result.returncode:
            raise ExtractionError(
                f"{tool} exited {result.returncode}; see {self.directory / 'stderr.log'}"
            )


class _ChainNetStages(Commands):
    """Keep a verified prefix of successful commands under the workflow's edge lock."""

    def __init__(self, directory, tools, identity, *, lock_fd):
        super().__init__(directory, tools, log="command-attempts.jsonl", lock_fd=lock_fd)
        self.path = directory / "chain-net-stages.json"
        self.identity = identity
        self.stages = []
        self.index = 0
        if self.path.is_file():
            saved = json.loads(self.path.read_text(encoding="utf-8"))
            if saved["identity"] == identity:
                self.stages = saved["stages"]

    def _save(self):
        temporary = self.path.with_suffix(".tmp")
        temporary.write_text(
            json.dumps({"identity": self.identity, "stages": self.stages}, indent=2) + "\n",
            encoding="utf-8",
        )
        temporary.replace(self.path)

    def run(self, tool, *args, outputs, stdout="stdout.log"):
        command = self.command(tool, args)
        start = perf_counter()
        if self.index < len(self.stages):
            entry = self.stages[self.index]
            checksums = entry["outputs"]
            if (entry["command"] == command and set(checksums) == set(outputs)
                    and all((self.directory / name).is_file()
                            and sha256_file(self.directory / name) == checksums[name]
                            for name in outputs)):
                self.index += 1
                log_memory_phase("terminal", f"reused {tool}", started=start)
                return

        # Invalidate downstream stages before replacing any output they depend on.
        if self.index < len(self.stages):
            del self.stages[self.index:]
            self._save()
        for name in outputs:
            (self.directory / name).unlink(missing_ok=True)
        super().run(tool, *args, stdout=stdout)
        elapsed = perf_counter() - start
        if missing := [name for name in outputs if not (self.directory / name).is_file()]:
            raise ExtractionError(f"{tool} did not produce {', '.join(missing)}")
        self.stages.append({
            "command": command,
            "wall_seconds": elapsed,
            "outputs": {name: sha256_file(self.directory / name) for name in outputs},
        })
        self._save()
        self.index += 1
        log_memory_phase("terminal", f"finished {tool}", started=start, children=True)

    def write_commands(self):
        (self.directory / "commands.jsonl").write_text(
            "".join(json.dumps(stage["command"]) + "\n" for stage in self.stages[:self.index]),
            encoding="utf-8",
        )


def _input_stamp(path):
    stat = path.stat()
    return [stat.st_size, stat.st_mtime_ns]


def make_twobit(directory, tools, hal, genome):
    cmd = Commands(directory, tools)
    cmd.run("halStats", hal, "--chromSizes", genome, stdout="hal.sizes")
    cmd.run("hal2fasta", hal, genome, stdout="genome.fa")
    cmd.run("faToTwoBit", "genome.fa", "genome.2bit")
    (directory / "genome.fa").unlink()
    cmd.run("twoBitInfo", "genome.2bit", "genome.sizes")
    expected = _parse_sequence_lengths((directory / "hal.sizes").read_text())
    actual = _parse_sequence_lengths((directory / "genome.sizes").read_text())
    if not expected or expected != actual:
        raise ExtractionError(f"twoBit and HAL sequence inventories disagree for {genome}")


def extract_terminal(directory, tools, hal, query, target, settings, two_bits, *, lock_fd=None):
    """Return an existing saved-edge descriptor for the exact terminal block grouping."""
    if settings["method"] == "halsynteny":
        cmd = Commands(directory, tools)
        output = Path("halsynteny.psl")
        invocation = build_halsynteny_command(
            tools["halSynteny"], hal, output, query, target,
            settings["min_block_size"], settings["max_anchor_distance"],
        )
        cmd.run("halSynteny", *invocation[1:])
        if not (directory / output).is_file():
            raise ExtractionError("halSynteny did not produce its requested PSL")
        return {"format": "psl", "path": str(output)}

    query_dir, target_dir = (two_bits / genome for genome in (query, target))
    qsize, tsize = (path / "genome.sizes" for path in (query_dir, target_dir))
    qbit, tbit = (path / "genome.2bit" for path in (query_dir, target_dir))
    gap = settings["linear_gap"]
    tools_used = ("halStats",) if gap is None else ()
    tools_used += ("halLiftover", "pslPosTarget", "axtChain", "chainSort", "chainNet", "netSyntenic")
    cmd = _ChainNetStages(directory, tools, {
        "version": 1,
        "query": query,
        "target": target,
        "settings": settings,
        "inputs": {str(path): _input_stamp(path) for path in (Path(hal), qsize, tsize, qbit, tbit)},
        "tools": {name: [tools[name], _input_stamp(Path(tools[name]))] for name in tools_used},
    }, lock_fd=lock_fd)
    sizes = _parse_sequence_lengths(qsize.read_text())
    (directory / "query.bed").write_text("".join(
        f"{name}\t0\t{length}\n" for name, length in sizes.items() if length
    ))
    if gap is None:
        cmd.run("halStats", hal, "--branchLength", query,
                stdout="branch-length.txt", outputs=("branch-length.txt",))
        distance = float((directory / "branch-length.txt").read_text().strip())
        # axtChain requires this argument. Follow Cactus hal2chains' distance rule.
        gap = "medium" if distance < 1.0 else "loose"
    cmd.run("halLiftover", hal, query, "query.bed", target, "raw.psl", "--outPSL",
            outputs=("raw.psl",))
    cmd.run("pslPosTarget", "raw.psl", "positive-target.psl", outputs=("positive-target.psl",))
    score = settings["chain_min_score"]
    chain_flags = [] if score is None else [f"-minScore={score}"]
    cmd.run("axtChain", "-psl", f"-linearGap={gap}", *chain_flags,
            "positive-target.psl", tbit, qbit, "unsorted.chain", outputs=("unsorted.chain",))
    cmd.run("chainSort", "unsorted.chain", "score-sorted.chain", outputs=("score-sorted.chain",))
    net_flags = []
    for key, flag in (("net_min_space", "minSpace"), ("net_min_fill", "minFill"),
                      ("net_min_score", "minScore")):
        if settings[key] is not None:
            net_flags.append(f"-{flag}={settings[key]}")
    if settings["include_haplotypes"]:
        net_flags.append("-inclHap")
    cmd.run("chainNet", *net_flags, "score-sorted.chain", tsize, qsize, "target.net", "query.net",
            outputs=("target.net", "query.net"))
    cmd.run("netSyntenic", "query.net", "query.syntenic.net", outputs=("query.syntenic.net",))
    cmd.write_commands()
    return {"format": "chain-net", "path": "query.syntenic.net",
            "chains": "score-sorted.chain", "net_side": "query"}
