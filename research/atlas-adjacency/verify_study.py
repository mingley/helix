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


def check_runs(chromosomes, baseline, boundary_counts, observed):
    states = [dict(s, maximal_runs=0, occupied_chromosomes=0, synthetic_joins=0) for s in STATES]
    for row, old in zip(chromosomes, baseline["chromosomes"], strict=True):
        require(row["name"] == old["name"] and row["length"] == old["length"],
                "run audit and single-base atlas scopes differ")
        for i, state in enumerate(states):
            mask = "masked" if state["masked"] else "unmasked"
            positions = sum(old["classes"][state["class"]][mask].values())
            internal_edges = sum(row["counts"][i * len(states) + i])
            runs = positions - internal_edges
            require(0 <= runs <= positions and (runs > 0) == (positions > 0),
                    f"{row['name']}/{state['class']}/{mask}: inconsistent number of runs")
            state["maximal_runs"] += runs
            state["occupied_chromosomes"] += int(runs > 0)
            state["synthetic_joins"] += max(0, runs - 1)
    changes = sum(v["all"] for k, v in boundary_counts.items() if k != "neither")
    expected = {"maximal_runs": sum(s["maximal_runs"] for s in states),
                "occupied_chromosome_states": sum(s["occupied_chromosomes"] for s in states),
                "synthetic_joins": sum(s["synthetic_joins"] for s in states),
                "nonempty_chromosomes": sum(row["length"] > 0 for row in chromosomes),
                "true_boundary_changes": changes, "states": states}
    require(observed == expected and expected["maximal_runs"] == changes + expected["nonempty_chromosomes"],
            "maximal runs or concatenation accounting differs from the single-base atlas")


def check_rotation(chromosomes, observed):
    # Rotate one edge indicator through the linear chromosome's edge slots.
    # Each annotation change coincides once with each mask change in a full cycle.
    totals = dict(edge_slots=0, annotation_changes=0, mask_changes=0, observed_both=0)
    expected = Fraction(0)
    details = []
    for chrom in chromosomes:
        slots = max(0, chrom["length"] - 1)
        a = m = both = 0
        for i, counts in enumerate(chrom["counts"]):
            left, right = divmod(i, len(STATES))
            weight = sum(counts)
            annotation_change = STATES[left]["class"] != STATES[right]["class"]
            mask_change = STATES[left]["masked"] != STATES[right]["masked"]
            a += weight * annotation_change
            m += weight * mask_change
            both += weight * (annotation_change and mask_change)
        mean = Fraction(a * m, slots) if slots else Fraction(0)
        expected += mean
        counts = dict(edge_slots=slots, annotation_changes=a, mask_changes=m, observed_both=both)
        for key in totals:
            totals[key] += counts[key]
        direction = {"<": "below", "=": "equal", ">": "above"}[relation(both, mean)]
        details.append(dict(counts, name=chrom["name"], expected_both=label_fraction(mean),
                            observed_vs_expected=direction))
    ratio = totals["observed_both"] / expected if expected else None
    result = dict(totals, selection="post_hoc",
                  model="within_chromosome_cyclic_rotation_of_mask_change_edge_indicators",
                  expected_both=label_fraction(expected), observed_over_expected=label_fraction(ratio),
                  chromosomes=details)
    require(observed == result, "within-chromosome boundary rotation control differs")


def verify(report, study, baseline):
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
    require(baseline["atlas"] == report["atlas"] and baseline["reference"]["sha256"] == report["reference"]["sha256"],
            "single-base atlas and adjacency sources differ")
    check_runs(rows, baseline, boundary_counts, study["run_fragmentation"])
    check_rotation(rows, study["boundary_rotation_control"])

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
    baseline = Path(__file__).resolve().parents[1] / "atlas-composition" / "soft-mask" / "summary.json"
    verify(json.loads(args.counts.read_bytes()), json.loads(args.study.read_bytes()), json.loads(baseline.read_bytes()))
    print("Verified 3,072 nuclear word comparisons, 96 CG mask comparisons and the primary boundary, run and rotation results.")
