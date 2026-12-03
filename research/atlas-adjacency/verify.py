#!/usr/bin/env python3
"""Replay all forward adjacency cells from raw primary hg38 sequence and annotation."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np


COMPOSITION = Path(__file__).resolve().parents[1] / "atlas-composition"
MASK_SUMMARY_SHA256 = "121ebc4ecbd9e606279b8d4e32e5422050cc4dc05c24f5740d497239bcd98fd1"


def source_module(filename):
    # Both studies have a verify.py. Resolve the intended source by its path.
    spec = importlib.util.spec_from_file_location(f"atlas_composition_{filename}", COMPOSITION / f"{filename}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


source = source_module("verify")
mito = source_module("mitochondrial_control")
require = source.require
BASES = source.BASES
CLASSES = tuple(source.FROZEN_LENGTHS)
STATE_ORDER = [{"class": label, "masked": masked} for label in CLASSES for masked in (False, True)]
N_STATES, N_BASES = len(STATE_ORDER), len(BASES)
N_SYMBOLS = N_STATES * N_BASES

# Each symbol encodes one class, soft-mask bit and nucleotide. The twoBit
# reader's lowercase and uppercase versions of N are distinct symbols.
BASE_LOOKUP = np.full(256, 255, dtype=np.uint8)
for code, char in enumerate(BASES + BASES.lower()):
    BASE_LOOKUP[ord(char)] = code


def endpoint(symbol):
    return None if symbol is None else {"state": symbol // N_BASES, "base": symbol % N_BASES}


def chromosome_pairs(reference, chrom, length, raw_layers, window=1 << 20):
    require(window > 0, "window size must be positive")
    # Position classes follow from membership in three nested unions. Each
    # union reduces the outside-class number by one, regardless of isoform
    # multiplicity or strand. Interval cursors retain coverage across windows.
    unions = [iter(source.merged(layer)) for layer in raw_layers]
    active = [next(intervals, None) for intervals in unions]
    counts = np.zeros(N_SYMBOLS ** 2, dtype=np.int64)
    first = previous = None
    for start in range(0, length, window):
        end = min(start + window, length)
        dna = reference.fetch(chrom, start, end, masked=True).encode("ascii")
        require(len(dna) == end - start, f"{chrom}: reference window width differs")
        symbols = BASE_LOOKUP[np.frombuffer(dna, dtype=np.uint8)]
        require(symbols.max() < 2 * N_BASES, f"{chrom}: unexpected reference symbol")
        symbols += (len(CLASSES) - 1) * 2 * N_BASES
        for layer, intervals in enumerate(unions):
            block = active[layer]
            while block is not None and block[0] < end:
                left, right = block
                symbols[max(start, left) - start:min(end, right) - start] -= 2 * N_BASES
                if right > end:
                    break
                block = next(intervals, None)
            active[layer] = block

        # Within-window links and the single link from the previous window.
        # Each chromosome call starts with an empty predecessor.
        head = int(symbols[0])
        if previous is None:
            first = head
        else:
            counts[previous * N_SYMBOLS + head] += 1
        pairs = symbols[:-1].astype(np.uint16) * N_SYMBOLS + symbols[1:]
        counts += np.bincount(pairs, minlength=N_SYMBOLS ** 2)
        previous = int(symbols[-1])

    # The accumulator naturally has axes left state, left base, right state,
    # right base. The report indexes state pairs as rows and base pairs as columns.
    matrix = counts.reshape(N_STATES, N_BASES, N_STATES, N_BASES).transpose(0, 2, 1, 3)
    return matrix.reshape(N_STATES ** 2, N_BASES ** 2), endpoint(first), endpoint(previous)


def checked_matrix(cells, expected, size, label):
    require(isinstance(cells, list) and len(cells) == N_STATES ** 2, f"{label}: bad state-pair count")
    for row in cells:
        require(isinstance(row, list) and len(row) == N_BASES ** 2
                and all(type(n) is int and 0 <= n <= size for n in row),
                f"{label}: expected 25 nonnegative integer counts per state pair")
    observed = np.asarray(cells, dtype=np.int64)
    diff = np.argwhere(observed != expected)
    if diff.size:
        state_pair, base_pair = diff[0]
        raise ValueError(f"{label}: state-pair {state_pair}, base-pair {base_pair}: "
                         f"independent {expected[state_pair, base_pair]}, reported {observed[state_pair, base_pair]}")
    require(int(observed.sum()) == size, f"{label}: unexpected number of linear edges")
    return observed


def check_endpoint(observed, expected, label):
    require(observed == expected and (observed is None or
            all(type(observed[k]) is int for k in ("state", "base"))), f"{label}: endpoint differs")


def check_marginals(matrix, first, last, old):
    # Every position has one outgoing edge except the last, and one incoming
    # edge except the first. Restore these positions before the single-base check.
    tensor = matrix.reshape(N_STATES, N_STATES, N_BASES, N_BASES)
    outgoing = tensor.sum(axis=(1, 3))
    incoming = tensor.sum(axis=(0, 2))
    if first is not None:
        incoming[first["state"], first["base"]] += 1
        outgoing[last["state"], last["base"]] += 1
    expected = [[old["classes"][s["class"]]["masked" if s["masked"] else "unmasked"][b.lower()]
                 for b in BASES] for s in STATE_ORDER]
    require(np.array_equal(outgoing, expected) and np.array_equal(incoming, expected),
            f"{old['name']}: adjacency marginals differ from retained single-base counts")


def mitochondrial_pairs():
    sequence, regions, _ = mito.genbank_regions()
    # checked_partition verifies GenBank/UCSC sequence equality and exact
    # coincidence of curated transcript, exon and CDS coverage on chrM.
    dna, _, _ = mito.checked_partition(sequence, regions["CDS"])
    counts = np.zeros((N_STATES ** 2, N_BASES ** 2), dtype=np.int64)
    first = last = None
    for position, letter in enumerate(dna):
        cls = 0 if position in regions["CDS"] else 3
        current = {"state": 2 * cls + int(letter.islower()), "base": BASES.index(letter.upper())}
        if last is None:
            first = current
        else:
            row = last["state"] * N_STATES + current["state"]
            col = last["base"] * N_BASES + current["base"]
            counts[row, col] += 1
        last = current
    return counts, first, last


def verify(reference_path, report_path):
    report = json.loads(report_path.read_bytes())
    require(type(report["schema_version"]) is int and report["schema_version"] == 1
            and report["operation"] == "atlas_adjacency", "unknown adjacency report")
    require(report["base_order"] == BASES and report["state_order"] == STATE_ORDER
            and all(type(s["masked"]) is bool for s in report["state_order"]), "axis labels differ")

    baseline_bytes = (COMPOSITION / "soft-mask" / "summary.json").read_bytes()
    require(hashlib.sha256(baseline_bytes).hexdigest() == MASK_SUMMARY_SHA256, "single-base baseline hash differs")
    baseline = json.loads(baseline_bytes)
    manifest_bytes = (source.ATLAS / "manifest.json").read_bytes()
    manifest = json.loads(manifest_bytes)
    require(tuple(manifest["primary_chromosomes"]) == source.CHROMOSOMES, "primary atlas scope differs")
    genepred_path = source.ATLAS / source.GENEPRED
    genepred_hash = source.file_sha256(genepred_path)
    require(genepred_hash == manifest["files"][source.GENEPRED] == source.GENEPRED_SHA256, "genePred hash differs")
    identity = {k: manifest[k] for k in ("assembly", "annotation", "coordinate_system")}
    identity.update(manifest_sha256=hashlib.sha256(manifest_bytes).hexdigest(),
                    catalog_sha256=source.file_sha256(source.ATLAS / "genes.json"))
    require(identity["catalog_sha256"] == manifest["files"]["genes.json"]
            and identity == report["atlas"] == baseline["atlas"], "atlas identity differs")
    for item in (report, baseline):
        require(tuple(r["name"] for r in item["chromosomes"]) == source.CHROMOSOMES,
                "primary chromosome set or order differs")

    ref_hash = source.file_sha256(reference_path)
    ref_identity = baseline["reference"].copy()
    declared = report["reference"]["declared_assembly"]
    ref_identity["declared_assembly"] = declared
    require(ref_hash == ref_identity["sha256"] and declared in (None, "GRCh38")
            and ref_identity == report["reference"], "reference identity differs")

    total = np.zeros((N_STATES ** 2, N_BASES ** 2), dtype=np.int64)
    positions = edges = nonzero = 0
    with source.TwoBitReader(reference_path) as reference:
        require(reference.file_bytes == ref_identity["file_bytes"]
                and reference.byte_order == ref_identity["byte_order"]
                and reference.version == ref_identity["format_version"], "twoBit metadata differs")
        sizes = reference.sequence_sizes
        geometry, models = source.read_genepred(genepred_path, sizes)
        for chrom, row, old in zip(source.CHROMOSOMES, report["chromosomes"], baseline["chromosomes"], strict=True):
            length = sizes[chrom]
            require(type(row["length"]) is int and row["length"] == length == old["length"], f"{chrom}: length differs")
            expected, first, last = chromosome_pairs(reference, chrom, length, geometry.pop(chrom))
            size = max(length - 1, 0)
            matrix = checked_matrix(row["counts"], expected, size, chrom)
            check_endpoint(row["first"], first, f"{chrom} first")
            check_endpoint(row["last"], last, f"{chrom} last")
            check_marginals(matrix, first, last, old)
            if chrom == "chrM":
                control, api_first, api_last = mitochondrial_pairs()
                require(np.array_equal(control, matrix) and (first, last) == (api_first, api_last),
                        "chrM differs from the scalar UCSC API/GenBank adjacency control")
            total += expected
            positions += length
            edges += size
            nonzero += int(np.count_nonzero(matrix))
    checked_matrix(report["total"], total, edges, "all primary chromosomes")

    return {
        "schema_version": 1,
        "reference_sha256": ref_hash,
        "genepred_sha256": genepred_hash,
        "atlas_manifest_sha256": identity["manifest_sha256"],
        "catalog_sha256": identity["catalog_sha256"],
        "single_base_report_sha256": MASK_SUMMARY_SHA256,
        "retained_raw_models": models,
        "verified_chromosomes": len(source.CHROMOSOMES),
        "verified_bases": positions,
        "verified_linear_edges": edges,
        "verified_chromosome_cells": len(source.CHROMOSOMES) * total.size,
        "nonzero_chromosome_cells": nonzero,
        "verified_aggregate_cells": total.size,
        "verified_endpoint_marginal_cells": len(source.CHROMOSOMES) * N_SYMBOLS * 2,
        "mitochondrial_source_control": {
            "ucsc_api_sha256": mito.SOURCES[mito.UCSC_DNA][1],
            "genbank_sha256": mito.SOURCES[mito.GENBANK][1],
            "verified_cells": total.size,
            "verified_linear_edges": mito.LENGTH - 1,
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.reference, args.report), indent=2, sort_keys=True))
