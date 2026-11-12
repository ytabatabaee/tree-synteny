#!/usr/bin/env python3
"""Run one halSynteny edge atomically and validate its complete PSL."""

from __future__ import annotations

import argparse
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--hal", type=Path, required=True)
    parser.add_argument("--child", required=True)
    parser.add_argument("--parent", required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--min-block-size", type=int, default=100_000)
    parser.add_argument("--max-anchor-distance", type=int, default=1_000_000)
    parser.add_argument("--timeout-seconds", type=int, default=86400)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    final = args.output_dir / f"{args.child}.psl"
    temporary = args.output_dir / f"{args.child}.psl.tmp"
    log = args.output_dir / f"{args.child}.halSynteny.log"
    runtime = args.output_dir / f"{args.child}.runtime.json"
    validation = args.output_dir / f"{args.child}.validation.json"
    if final.is_file() and final.stat().st_size > 0 and validation.is_file() and validation.stat().st_size > 0:
        return 0
    temporary.unlink(missing_ok=True)
    command = [
        "halSynteny", str(args.hal), str(temporary), "--queryGenome", args.child,
        "--targetGenome", args.parent, "--minBlockSize", str(args.min_block_size),
        "--maxAnchorDistance", str(args.max_anchor_distance),
    ]
    started = time.monotonic()
    status = "failed"
    error = ""
    returncode: int | None = None
    with log.open("w", encoding="utf-8") as handle:
        try:
            completed = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT,
                                       check=False, timeout=args.timeout_seconds,
                                       env={**os.environ, "PATH": f"{Path.cwd() / '.hal-env' / 'bin'}:{os.environ.get('PATH', '')}"})
            returncode = completed.returncode
            if returncode != 0:
                error = f"halSynteny exited with status {returncode}"
            elif temporary.stat().st_size == 0:
                error = "halSynteny exited successfully but produced an empty PSL"
            else:
                validator = [sys.executable, "scripts/summarize_halsynteny_psl.py",
                             "--psl", str(temporary), "--child", args.child,
                             "--parent", args.parent, "--chrom", "PalaeognathaeAnc3refChr301",
                             "--start", "0", "--end", "10000000", "--output",
                             str(validation)]
                checked = subprocess.run(validator, stdout=handle, stderr=subprocess.STDOUT,
                                         check=False, env={**os.environ, "PYTHONPATH": "src"})
                if checked.returncode == 0:
                    os.replace(temporary, final)
                    status = "complete"
                else:
                    error = f"PSL validation exited with status {checked.returncode}"
        except subprocess.TimeoutExpired:
            error = f"halSynteny exceeded timeout of {args.timeout_seconds} seconds"
        finally:
            temporary.unlink(missing_ok=True)
    payload = {
        "status": status, "child": args.child, "parent": args.parent,
        "command": command, "returncode": returncode, "error": error,
        "wall_seconds": time.monotonic() - started,
        "user_seconds": resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime,
        "system_seconds": resource.getrusage(resource.RUSAGE_CHILDREN).ru_stime,
        "max_rss_kb": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        "output_bytes": final.stat().st_size if final.exists() else 0,
    }
    runtime.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if status != "complete":
        raise SystemExit(error)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
