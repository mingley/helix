#!/usr/bin/env python3
"""Check window carry, axis order, mask/N status and terminal marginal corrections."""
from pathlib import Path
import runpy
import unittest

import numpy as np


oracle = runpy.run_path(str(Path(__file__).with_name("verify.py")))


class SequenceReference:
    def __init__(self, dna):
        self.dna = dna

    def fetch(self, chrom, start, end, *, masked):
        if not masked:
            raise AssertionError("oracle must preserve lowercase mask blocks")
        return self.dna[start:end]


def scalar(dna, layers):
    cells = np.zeros((64, 25), dtype=np.int64)
    states = []
    classes = {label: {stratum: dict.fromkeys("acgtn", 0) for stratum in ("masked", "unmasked")}
               for label in oracle["CLASSES"]}
    for pos, letter in enumerate(dna):
        cls = 3
        for index, intervals in enumerate(reversed(layers)):
            if any(left <= pos < right for left, right in intervals):
                cls = index
                break
        state = 2 * cls + int(letter.islower())
        base = "ACGTN".index(letter.upper())
        states.append({"state": state, "base": base})
        stratum = "masked" if letter.islower() else "unmasked"
        classes[oracle["CLASSES"][cls]][stratum][letter.lower()] += 1
    for left, right in zip(states, states[1:]):
        cells[left["state"] * 8 + right["state"], left["base"] * 5 + right["base"]] += 1
    return cells, states[0] if states else None, states[-1] if states else None, classes


class WindowTests(unittest.TestCase):
    def check_windows(self, dna, layers, windows):
        reference = SequenceReference(dna)
        expected, first, last, classes = scalar(dna, layers)
        for window in windows:
            with self.subTest(length=len(dna), window=window):
                matrix, start, end = oracle["chromosome_pairs"](reference, "toy", len(dna), layers, window)
                np.testing.assert_array_equal(matrix, expected)
                self.assertEqual((start, end), (first, last))
                self.assertEqual(int(matrix.sum()), max(0, len(dna) - 1))
                oracle["check_marginals"](matrix, start, end, {"name": "toy", "classes": classes})

    def test_overlapping_raw_layers_at_window_edges(self):
        dna = "nACGTaCgnTcAGtNNcaNC"
        layers = ([(1, 8), (5, 12), (14, 20)], [(2, 6), (5, 8), (14, 19)], [(3, 5), (6, 7), (16, 17)])
        self.check_windows(dna, layers, [1, 2, 3, 5, 7, 16, len(dna) + 1])

    def test_empty_and_single_base_are_linear(self):
        for dna in ("", "n", "T"):
            self.check_windows(dna, ([], [], []), [1, 8])


if __name__ == "__main__":
    unittest.main()
