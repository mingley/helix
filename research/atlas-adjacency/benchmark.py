#!/usr/bin/env python3
"""Time an identical chr19 query on a retained report and a freshly scanned reference."""
import argparse
import json
import os
from pathlib import Path
import statistics
import subprocess
import tempfile
import time

DIGEST = "1f67aaa17a77b327738fe750ab37430a85dddf73c7d9189385ad1839259acec0"
SELECT = ["--chromosome", "chr19", "--left", "exon_outside_cds/masked",
          "--right", "exon_outside_cds/masked", "--pair", "CG"]


def benchmark(binary, reference, atlas, report, rounds):
    query = [str(binary), "adjacency-query", *SELECT]
    scan = [str(binary), "reference", "--file", str(reference), "--assembly", "GRCh38",
            "--expect-sha256", DIGEST, "atlas-adjacency", "--atlas", str(atlas)]

    def read(path):
        return json.loads(subprocess.check_output([*query, "--report", str(path)]))

    expected = read(report)
    sources = ("retained", "rescan_then_query")
    elapsed = {source: [] for source in sources}
    with tempfile.TemporaryDirectory(prefix="helix-adjacency-") as temp:
        fresh = Path(temp) / "counts.json"

        def run(source):
            start = time.perf_counter_ns()
            if source == "rescan_then_query":
                with fresh.open("wb") as out:
                    subprocess.run(scan, stdout=out, check=True)
            actual = read(fresh if source == "rescan_then_query" else report)
            duration = time.perf_counter_ns() - start
            if actual != expected:
                raise ValueError("query results or input report identities differ")
            return duration

        for source in sources:
            run(source)
        for i in range(rounds):
            order = sources if i % 2 == 0 else sources[::-1]
            for source in order:
                elapsed[source].append(run(source))

    medians = {source: int(statistics.median_low(times)) for source, times in elapsed.items()}
    run_id = os.environ.get("GITHUB_RUN_ID")
    repository = os.environ.get("GITHUB_REPOSITORY")
    return {
        "schema_version": 1,
        "scope": "prebuilt release CLI, warm filesystem, one identical filtered query",
        "filters": expected["filters"],
        "reference_sha256": DIGEST,
        "report_sha256": expected["report_sha256"],
        "report_bytes": report.stat().st_size,
        "reference_bytes": reference.stat().st_size,
        "paired_rounds": rounds,
        "wall_ns": elapsed,
        "median_ns": medians,
        "ratio_of_medians": medians["rescan_then_query"] / medians["retained"],
        "runner_os": os.environ.get("RUNNER_OS"),
        "workflow_commit": os.environ.get("GITHUB_SHA"),
        "workflow_run": f"https://github.com/{repository}/actions/runs/{run_id}" if run_id and repository else None,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("target/release/helix"))
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--atlas", type=Path, default=Path("datasets/genome-atlas"))
    parser.add_argument("--report", type=Path, default=Path("research/atlas-adjacency/counts.json"))
    parser.add_argument("--rounds", type=int, default=5, help="odd number of alternating paired rounds")
    args = parser.parse_args()
    if args.rounds < 3 or args.rounds % 2 != 1:
        parser.error("--rounds must be odd and at least 3")
    print(json.dumps(benchmark(args.binary.resolve(), args.reference, args.atlas, args.report, args.rounds),
                     indent=2, sort_keys=True))
