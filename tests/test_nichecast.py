"""Synthetic offline checks for the installed package."""

from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd

from nichecast import panel_genes, predict, rank_fields
from nichecast.cli import main


class TestPredict(unittest.TestCase):
    def setUp(self):
        self.genes, self.targets = panel_genes("anchor")
        self.x = np.zeros((4, len(self.genes)))
        self.ids = ["A", "A", "B", "B"]

    def test_reference_values(self):
        reference = {
            "anchor": [[0.004106044, 0.012208139], [0.275270434, 0.246101569]],
            "wide": [[0.016778018, 0.018177178], [0.249370202, 0.246360739]],
        }
        for panel in reference:
            genes, targets = panel_genes(panel)
            self.assertFalse(set(genes) & set(targets))
            x = np.zeros((4, len(genes)), dtype=int)
            x[1, :3] = [1, 2, 3]
            x[2, 3:6] = [4, 5, 6]
            x[3] = 1
            y = predict(x, genes, self.ids, panel)
            self.assertEqual(y.columns.tolist(), ["field", *targets])
            np.testing.assert_allclose(y.iloc[:, 1:3], reference[panel], atol=1e-7, rtol=0)

    def test_reordering_and_target_mask(self):
        self.x[0, 4] = 5
        a = predict(self.x, self.genes, self.ids)
        b = predict(np.column_stack([self.x[::-1, ::-1], [9, 0, 5, 2]]),
                    [*self.genes[::-1], "EPCAM"], self.ids[::-1])
        pd.testing.assert_frame_equal(a, b)

    def test_invalid_channel(self):
        with self.assertRaisesRegex(ValueError, "Missing"):
            predict(self.x[:, 1:], self.genes[1:], self.ids)
        with self.assertRaisesRegex(ValueError, "unique"):
            predict(self.x, [self.genes[1], *self.genes[1:]], self.ids)

    def test_counts(self):
        for value in [np.nan, np.inf, -1, 0.2]:
            self.x[0, 0] = value
            with self.assertRaisesRegex(ValueError, "raw"):
                predict(self.x, self.genes, self.ids)

    def test_field_ids(self):
        for ids in [["", "A", "A", "B"], [None] * 4, self.ids[:3]]:
            with self.assertRaises(ValueError):
                predict(self.x, self.genes, ids)
        with self.assertRaisesRegex(ValueError, "32"):
            predict(np.zeros((33, len(self.genes))), self.genes, [1] * 33)


class TestRanking(unittest.TestCase):
    def setUp(self):
        self.pred = pd.DataFrame({
            "field": ["A", "B", "C"], "EPCAM": [0.6, 0.1, 0.3], "MS4A1": [0.1, 0.8, 0.1]
        })
        self.size = {"C": 10, "B": 10, "A": 10}

    def test_marker_shares(self):
        out = rank_fields(self.pred, self.size, markers=["EPCAM", "MS4A1"])
        self.assertEqual(list(out.field), ["B", "A", "C"])
        self.assertEqual(list(out.selected), [True, False, False])
        np.testing.assert_allclose(out.priority, [0.45, 0.35, 0.20])

    def test_tie_and_size(self):
        size = {"C": 20, "B": 60, "A": 10}
        a = rank_fields(self.pred, size, markers=["EPCAM"], fraction=0.5)
        b = rank_fields(self.pred.iloc[::-1], size, markers=["EPCAM"], fraction=0.5)
        pd.testing.assert_frame_equal(a, b)
        self.assertEqual(int(a.selected.sum()), 2)

    def test_invalid_size(self):
        for size in [{"A": 1}, {"A": 1, "B": 0, "C": 2}, {"A": 1, "B": 1, "D": 3}]:
            with self.assertRaises(ValueError):
                rank_fields(self.pred, size, markers="EPCAM")

    def test_invalid_budget(self):
        for fraction in [0, -0.3, 5, np.nan]:
            with self.assertRaises(ValueError):
                rank_fields(self.pred, self.size, markers="EPCAM", fraction=fraction)


class TestCLI(unittest.TestCase):
    def test_csv_roundtrip(self):
        with TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            folder = Path(tmp) / "demo"
            main(["demo", str(folder)])
            output = folder / "fractions.csv"
            main(["predict", str(folder / "cells.csv"), "--output", str(output)])
            self.assertEqual(output.read_bytes(), (folder / "predictions.csv").read_bytes())
            result = folder / "rank.csv"
            main(["rank", str(output), str(folder / "sizes.csv"), "--output", str(result)])
            self.assertEqual(result.read_bytes(), (folder / "ranking.csv").read_bytes())
            with self.assertRaises(SystemExit), redirect_stderr(StringIO()):
                main(["panel", "--output", str(output)])

    def test_duplicate_header(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "invalid.csv"
            path.write_text("field,ACE2,ACE2\nA,4,0\n")
            with self.assertRaises(SystemExit), redirect_stderr(StringIO()):
                main(["predict", str(path)])
