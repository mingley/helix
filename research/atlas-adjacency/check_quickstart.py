#!/usr/bin/env python3
"""Run the two first-query examples and measure materialized tracked files."""
import argparse
import json
from pathlib import Path
import subprocess


def footprint():
    files = subprocess.check_output(["git", "ls-files", "-z"]).split(b"\0")
    tracked = [Path(name.decode("utf-8")) for name in files if name]
    present = [p for p in tracked if p.is_file() or p.is_symlink()]
    return {
        "tracked_files": len(tracked),
        "materialized_files": len(present),
        "materialized_tracked_bytes": sum(p.lstat().st_size for p in present),
    }


def check(binary):
    def query(*filters):
        return json.loads(subprocess.check_output([str(binary), "adjacency-query", "--chromosome", "chrM", *filters]))

    broad = query("--pair", "CG")
    if (broad["physical_edges"], broad["called_edges"], broad["pair_counts"]) != (16_568, 16_566, {"CG": 435}):
        raise ValueError("the documented mitochondrial CG result differs from the retained source")
    crossing = query("--left", "cds/masked", "--right", "cds/unmasked", "--pair", "AT")
    if crossing["pair_counts"] != {"AT": 1} or crossing["physical_edges"] != 1:
        raise ValueError("the mitochondrial coding-mask boundary query differs")
    if crossing["report_sha256"] != broad["report_sha256"]:
        raise ValueError("queries used different reports")
    return {"documented_queries_checked": 2, "report_sha256": broad["report_sha256"], **footprint()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("target/release/helix"))
    args = parser.parse_args()
    print(json.dumps(check(args.binary.resolve()), sort_keys=True))
