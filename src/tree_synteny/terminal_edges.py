"""Generate direct leaf-edge block candidates with native HAL and Kent tools."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

from .extract import ExtractionError, build_halsynteny_command
from .hal import _parse_sequence_lengths

CHAIN_TOOLS = (
    "halStats", "hal2fasta", "halLiftover", "faToTwoBit", "twoBitInfo",
    "pslPosTarget", "axtChain", "chainSort", "chainNet", "netSyntenic",
)


class Commands:
    def __init__(self, directory: Path, tools: dict[str, str]) -> None:
        self.directory = directory
        self.tools = tools

    def run(self, tool, *args, stdout="stdout.log"):
        command = [self.tools[tool], *map(str, args)]
        with (self.directory / "commands.jsonl").open("a") as handle:
            handle.write(json.dumps(command) + "\n")
        mode = "a" if stdout == "stdout.log" else "w"
        with ((self.directory / stdout).open(mode) as output,
              (self.directory / "stderr.log").open("a") as errors):
            result = subprocess.run(command, check=False, cwd=self.directory, stdout=output, stderr=errors)
        if result.returncode:
            raise ExtractionError(
                f"{tool} exited {result.returncode}; see {self.directory / 'stderr.log'}"
            )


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


def extract_terminal(directory, tools, hal, query, target, settings, two_bits):
    """Return an existing saved-edge descriptor for the exact terminal block grouping."""
    cmd = Commands(directory, tools)
    if settings["method"] == "halsynteny":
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
    sizes = _parse_sequence_lengths(qsize.read_text())
    (directory / "query.bed").write_text("".join(
        f"{name}\t0\t{length}\n" for name, length in sizes.items() if length
    ))
    gap = settings["linear_gap"]
    if gap is None:
        cmd.run("halStats", hal, "--branchLength", query, stdout="branch-length.txt")
        distance = float((directory / "branch-length.txt").read_text().strip())
        # axtChain requires this argument. Follow Cactus hal2chains' distance rule.
        gap = "medium" if distance < 1.0 else "loose"
    cmd.run("halLiftover", hal, query, "query.bed", target, "raw.psl", "--outPSL")
    cmd.run("pslPosTarget", "raw.psl", "positive-target.psl")
    score = settings["chain_min_score"]
    chain_flags = [] if score is None else [f"-minScore={score}"]
    cmd.run("axtChain", "-psl", f"-linearGap={gap}", *chain_flags,
            "positive-target.psl", tbit, qbit, "unsorted.chain")
    cmd.run("chainSort", "unsorted.chain", "score-sorted.chain")
    net_flags = []
    for key, flag in (("net_min_space", "minSpace"), ("net_min_fill", "minFill"),
                      ("net_min_score", "minScore")):
        if settings[key] is not None:
            net_flags.append(f"-{flag}={settings[key]}")
    if settings["include_haplotypes"]:
        net_flags.append("-inclHap")
    cmd.run("chainNet", *net_flags, "score-sorted.chain", tsize, qsize, "target.net", "query.net")
    cmd.run("netSyntenic", "query.net", "query.syntenic.net")
    # Only these two files are required to recover the exact fill components.
    for name in ("positive-target.psl", "unsorted.chain"):
        (directory / name).unlink()
    return {"format": "chain-net", "path": "query.syntenic.net",
            "chains": "score-sorted.chain", "net_side": "query"}
