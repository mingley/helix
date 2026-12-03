#!/usr/bin/env python3
"""Recalculate all adjacency-study statistics from the retained integer counts."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

BASES = "ACGT"
WORDS = tuple(a + b for a in BASES for b in BASES)
CLASSES = ("cds", "exon_outside_cds", "transcript_span_outside_exon", "outside_transcript_span")
STATES = [{"class": name, "masked": masked} for name in CLASSES for masked in (False, True)]
NUCLEAR = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def label_fraction(value):
    if value is None:
        return None
    return {"numerator": str(value.numerator), "denominator": str(value.denominator)}


def relation(value, other):
    if value is None or other is None:
        return "?"
    if value == other:
        return "="
    return "<" if value < other else ">"


def called_values(row):
    return {word: row["ACGTN".index(word[0]) * 5 + "ACGTN".index(word[1])] for word in WORDS}


def opportunity(cells, word):
    total = sum(cells.values())
    left = sum(n for w, n in cells.items() if w[0] == word[0])
    right = sum(n for w, n in cells.items() if w[1] == word[1])
    value = Fraction(cells[word] * total, left * right) if left and right else None
    return value, total, left, right


def verify(report, study):
    require(report["operation"] == "atlas_adjacency" and report["base_order"] == "ACGTN"
            and report["state_order"] == STATES, "unsupported adjacency axes")
    require(study["operation"] == "atlas_adjacency_study" and study["schema_version"] == 1
            and study["reference"] == report["reference"] and study["atlas"] == report["atlas"],
            "study identity differs from the counts")
    rows = report["chromosomes"]
    require([r["name"] for r in rows] == NUCLEAR + ["chrM"]
            and study["nuclear_chromosomes"] == NUCLEAR, "chromosome scope differs")
    require(study["nuclear_word_comparisons"] == len(NUCLEAR) * len(STATES) * len(WORDS),
            "incorrect number of nuclear word comparisons")

    boundary_counts = {k: dict(all=0, called_called=0, touching_n=0)
                       for k in ("neither", "annotation_only", "mask_only", "both")}
    for chromosome in rows:
        for i, row in enumerate(chromosome["counts"]):
            left_state, right_state = divmod(i, len(STATES))
            cross_class = STATES[left_state]["class"] != STATES[right_state]["class"]
            cross_mask = STATES[left_state]["masked"] != STATES[right_state]["masked"]
            kind = ("neither", "mask_only", "annotation_only", "both")[2 * cross_class + cross_mask]
            physical, called = sum(row), sum(called_values(row).values())
            boundary_counts[kind]["all"] += physical
            boundary_counts[kind]["called_called"] += called
            boundary_counts[kind]["touching_n"] += physical - called
    totals = {key: sum(k[key] for k in boundary_counts.values()) for key in ("all", "called_called", "touching_n")}
    require(totals["all"] == sum(max(0, c["length"] - 1) for c in rows), "linear edge sum differs")
    require(study["primary_edges"] == dict(totals, by_boundary=boundary_counts), "boundary totals differ")

    require(len(study["states"]) == len(STATES), "missing study stratum")
    cg_by_state = []
    for index, (state, result) in enumerate(zip(STATES, study["states"], strict=True)):
        require(all(result[key] == val for key, val in state.items()), "study state order differs")
        diagonal = index * len(STATES) + index
        counts = [called_values(r["counts"][diagonal]) for r in rows[:-1]]
        require(set(result["words"]) == set(WORDS), "word set differs")
        for word in WORDS:
            values = [opportunity(c, word)[0] for c in counts]
            signs = "".join(relation(v, 1) for v in values)
            observed = {"depleted": signs.count("<"), "equal": signs.count("="),
                        "enriched": signs.count(">"), "undefined": signs.count("?"), "per_chromosome": signs}
            require(observed == result["words"][word], f"{state}/{word}: outcomes differ")
        cg_by_state.append([opportunity(c, "CG")[0] for c in counts])
        pooled = {word: sum(c[word] for c in counts) for word in WORDS}
        ratio, total, left, right = opportunity(pooled, "CG")
        expected = {"observed": pooled["CG"], "called_called": total, "left_c": left,
                    "right_g": right, "ratio": label_fraction(ratio)}
        require(expected == result["pooled_nuclear_cg"], f"{state}: pooled CG differs")

    require(len(study["masked_vs_unmasked_cg"]) == len(CLASSES), "comparison class count differs")
    for i, (label, result) in enumerate(zip(CLASSES, study["masked_vs_unmasked_cg"], strict=True)):
        expected = {"class": label, "masked_lower": [], "masked_higher": [], "equal": [], "undefined": []}
        keys = {"?": "undefined", "=": "equal", "<": "masked_lower", ">": "masked_higher"}
        for chrom, u, m in zip(NUCLEAR, cg_by_state[2 * i], cg_by_state[2 * i + 1], strict=True):
            expected[keys[relation(m, u)]].append(chrom)
        require(result == expected, f"{label}: mask comparisons differ")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", type=Path)
    parser.add_argument("study", type=Path)
    args = parser.parse_args()
    verify(json.loads(args.counts.read_bytes()), json.loads(args.study.read_bytes()))
    print("Verified 3,072 nuclear word comparisons, 96 CG mask comparisons and all primary boundary totals.")
