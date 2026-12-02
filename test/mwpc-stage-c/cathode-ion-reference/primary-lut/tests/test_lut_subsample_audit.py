#!/usr/bin/env python3
"""Regression tests for old and new 2100 V primary LUT NPZ schemas.

Synthetic temporary LUT only. Does not open real archive or sealed events.
"""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import lut_subsample_audit as audit


class FakeZ:
    def __init__(self, **arrays):
        self.values = arrays
        self.files = list(arrays)
    def __getitem__(self, key):
        return self.values[key]


class LegacyRecordSourceTests(unittest.TestCase):
    def test_stored_flag_is_preferred(self):
        with tempfile.TemporaryDirectory() as d:
            z = FakeZ(rec_extra=np.array([1, 1, 0, 0], dtype=bool))
            src, how = audit.record_sources(
                Path(d), z, {"records_extra": 2, "records_archive": 2}, 4)
            self.assertEqual(how, "stored")
            self.assertEqual(src.tolist(), [True, True, False, False])

    def test_legacy_sorted_extra_ids(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / "extra_events.txt").write_text("extra_0000\nextra_0001\n")
            (root / "train_events.txt").write_text("muon_0000\nmuon_0001\n")
            src, how = audit.record_sources(root, FakeZ(),
                {"records_extra": 3, "records_archive": 2}, 5)
            self.assertEqual(src.tolist(), [True, True, True, False, False])
            self.assertIn("inferred", how)

    def test_unknown_legacy_order_never_invents_sources(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / "extra_events.txt").write_text("extra_0000\n")
            (root / "train_events.txt").write_text("archive_0000\n")
            src, how = audit.record_sources(root, FakeZ(),
                {"records_extra": 2, "records_archive": 2}, 4)
            # Archive_0000 sorts before extra_0000, so inference would be unsafe.
            self.assertIsNone(src)
            self.assertIn("unknown", how)

    def test_bad_metadata_fails_closed(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaisesRegex(RuntimeError, "counts inconsistent"):
                audit.record_sources(Path(d), FakeZ(),
                    {"records_extra": 9, "records_archive": 2}, 4)

    def test_end_to_end_legacy_npz(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            lut = root / "legacy_lut"
            lut.mkdir()
            (lut / "extra_events.txt").write_text("extra_0000\n")
            (lut / "train_events.txt").write_text("muon_0000\n")
            (lut / "lut.json").write_text(json.dumps({
                "records": 1200, "records_extra": 900,
                "records_archive": 300, "cells": 2}))
            np.savez_compressed(lut / "lut.npz",
                rec_n=np.ones(1200, dtype=int),
                rec_cell=np.repeat([0, 1], 600),
                cl_N_fC=np.linspace(1.0, 2.0, 1200),
                cl_r_eff_um=np.linspace(18.0, 45.0, 1200))
            out = root / "audit"
            with patch.object(sys, "argv", [
                "lut_subsample_audit.py", "--lut", str(lut),
                "--out", str(out), "--sizes", "100,250,500",
                "--replicates", "3"]):
                audit.main()
            data = json.loads((out / "sampling_precision.json").read_text())
            self.assertIn("inferred", data["source_classification"])
            self.assertEqual(len(data["rows"]), 6)
            self.assertEqual({r["cell"] for r in data["rows"]}, {0, 1})
            cell0 = [r for r in data["rows"] if r["cell"] == 0]
            self.assertTrue(all(r["extra_records"] == 600 for r in cell0))
            self.assertTrue(all(r["archive_records"] == 0 for r in cell0))
            self.assertTrue((out / "sampling_precision.csv").is_file())


if __name__ == "__main__":
    unittest.main()
