"""Tests for v103 Compare Two Sequences by Restriction Digest with 3-tier adaptive enzyme pool."""

from __future__ import annotations

import importlib.util
import unittest

from pybioedit.models import (
    SequenceRecord,
    suggest_diagnostic_digests,
)


class TestDigestCompareV103(unittest.TestCase):
    def test_standard_plasmids_use_tier1_6bp_and_exclude_uncut_circular(self) -> None:
        # Two circular plasmids > 1200 bp differing by a 600 bp insert between EcoRI and BamHI
        backbone_1 = "A" * 500
        backbone_2 = "C" * 700
        seq_a = backbone_1 + "GAATTC" + ("T" * 100) + "GGATCC" + backbone_2
        seq_b = backbone_1 + "GAATTC" + ("T" * 700) + "GGATCC" + backbone_2

        rec_a = SequenceRecord.from_str("pEmpty", seq_a, topology="circular")
        rec_b = SequenceRecord.from_str("pInsert", seq_b, topology="circular")

        sugs, pool_desc = suggest_diagnostic_digests(rec_a, rec_b, concentration_pct=1.0, max_suggestions=3)
        self.assertGreaterEqual(len(sugs), 1)
        self.assertLessEqual(len(sugs), 3)
        self.assertIn(">=6 bp", pool_desc)
        self.assertNotIn("fallback", pool_desc)
        for s in sugs:
            self.assertFalse(s.digest_a.is_uncut_circular)
            self.assertFalse(s.digest_b.is_uncut_circular)
            self.assertNotEqual(s.sizes_a, s.sizes_b)
            self.assertGreaterEqual(s.separation_score, 0.04)

    def test_tier2_5bp_fallback_under_1000_bp(self) -> None:
        # Linear sequences ~700 bp with NO 6-bp sites, but differing in AvaII (GGWCC, 5-bp)
        seq_a = ("A" * 350) + "CCAGG" + ("A" * 345)
        seq_b = ("A" * 150) + "CCAGG" + ("A" * 545)
        rec_a = SequenceRecord.from_str("ShortA", seq_a, topology="linear")
        rec_b = SequenceRecord.from_str("ShortB", seq_b, topology="linear")

        sugs, pool_desc = suggest_diagnostic_digests(rec_a, rec_b, concentration_pct=1.5, max_suggestions=3)
        self.assertGreaterEqual(len(sugs), 1)
        self.assertIn("5 bp fallback", pool_desc)

    def test_tier3_4bp_fallback_under_500_bp(self) -> None:
        # Linear sequences ~300 bp with NO 6-bp or 5-bp sites, differing in AluI (AGCT, 4-bp)
        seq_a = ("A" * 150) + "AGCT" + ("A" * 146)
        seq_b = ("A" * 60) + "AGCT" + ("A" * 236)
        rec_a = SequenceRecord.from_str("TinyA", seq_a, topology="linear")
        rec_b = SequenceRecord.from_str("TinyB", seq_b, topology="linear")

        sugs, pool_desc = suggest_diagnostic_digests(rec_a, rec_b, concentration_pct=2.0, max_suggestions=3)
        self.assertGreaterEqual(len(sugs), 1)
        self.assertIn("4 bp fallback", pool_desc)
        self.assertTrue(any("AluI" in s.enzymes for s in sugs))

    def test_identical_sequences_yield_no_suggestions(self) -> None:
        seq = ("A" * 400) + "GAATTC" + ("C" * 400) + "GGATCC" + ("T" * 400)
        rec_a = SequenceRecord.from_str("SameA", seq, topology="circular")
        rec_b = SequenceRecord.from_str("SameB", seq, topology="circular")
        sugs, _desc = suggest_diagnostic_digests(rec_a, rec_b)
        self.assertEqual(sugs, [])

    def test_live_qt_compare_window_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.digest_compare_window import QtDigestCompareWindow

        app = QApplication.instance() or QApplication([])
        seq_a = ("A" * 500) + "GAATTC" + ("T" * 100) + "GGATCC" + ("C" * 600)
        seq_b = ("A" * 500) + "GAATTC" + ("T" * 700) + "GGATCC" + ("C" * 600)
        r1 = SequenceRecord.from_str("pEmpty", seq_a, topology="circular")
        r2 = SequenceRecord.from_str("pInsert", seq_b, topology="circular")

        win = QtDigestCompareWindow([r1, r2], initial_idx_a=0, initial_idx_b=1)
        self.assertGreaterEqual(len(win.suggestions), 1)
        self.assertEqual(win.sug_table.rowCount(), len(win.suggestions))
        # Ladder + 2 lanes per checked suggestion
        self.assertEqual(len(win.gel_canvas.lanes), 1 + 2 * len(win.suggestions))
        win.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
