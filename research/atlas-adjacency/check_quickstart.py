#!/usr/bin/env python3
"""Check the worked mitochondrial and chr19 queries and measure materialized tracked files."""
import argparse
from fractions import Fraction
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
    def query(chromosome, *filters):
        command = [str(binary), "adjacency-query", "--chromosome", chromosome, *filters]
        return json.loads(subprocess.check_output(command))

    broad = query("chrM", "--pair", "CG")
    if (broad["physical_edges"], broad["called_edges"], broad["pair_counts"]) != (16_568, 16_566, {"CG": 435}):
        raise ValueError("the documented mitochondrial CG result differs from the retained source")
    crossing = query("chrM", "--left", "cds/masked", "--right", "cds/unmasked", "--pair", "AT")
    if crossing["pair_counts"] != {"AT": 1} or crossing["physical_edges"] != 1:
        raise ValueError("the mitochondrial coding-mask boundary query differs")
    digests = {broad["report_sha256"], crossing["report_sha256"]}
    for mask, observed, total, left_c, right_g in (
        ("masked", 16_357, 885_460, 206_391, 206_679),
        ("unmasked", 51_029, 1_729_044, 449_111, 454_957),
    ):
        state = f"exon_outside_cds/{mask}"
        result = query("chr19", "--pair", "CG", "--left", state, "--right", state)
        expected = Fraction(observed * total, left_c * right_g)
        pair = {"observed": observed, "left_marginal": left_c, "right_marginal": right_g,
                "observed_expected": {"numerator": str(expected.numerator), "denominator": str(expected.denominator)}}
        if result["pair_counts"] != {"CG": observed} or result["called_edges"] != total or result["called_pair"] != pair:
            raise ValueError(f"the documented chr19 {mask} CpG example differs")
        digests.add(result["report_sha256"])
    if len(digests) != 1:
        raise ValueError("queries used different reports")
    return {"documented_queries_checked": 4, "report_sha256": broad["report_sha256"], **footprint()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("target/release/helix"))
    args = parser.parse_args()
    print(json.dumps(check(args.binary.resolve()), sort_keys=True))
