"""Tests for v113 Find engine (Exact, IUPAC, Regex, RevComp, overlapping, circular) and QtFindDialog."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

from pybioedit.models import (
    SequenceRecord,
    iupac_to_regex,
    reverse_complement_iupac,
    search_records,
)


class TestFindV113(unittest.TestCase):
    def test_exact_overlapping_and_gap_tolerant(self) -> None:
        rec = SequenceRecord.from_str("Seq1", "AA-AAA-T")
        hits = search_records([rec], "AAA", mode="exact", overlapping=True)
        # Ungapped is "AAAAAT" -> overlapping starts at 1..3, 2..4, 3..5
        self.assertEqual([(h.ungapped_start, h.ungapped_end) for h in hits], [(1, 3), (2, 4), (3, 5)])
        # First hit spans gap at col 2: cols 0..3
        self.assertEqual((hits[0].col_start, hits[0].col_end), (0, 3))

    def test_reverse_complement_exact_and_iupac(self) -> None:
        self.assertEqual(reverse_complement_iupac("GGWCC"), "GGWCC")
        self.assertEqual(reverse_complement_iupac("ARYK"), "MRYT")
        self.assertEqual(iupac_to_regex("GGWCC"), "GG[ATU]CC")

        # Forward has "GAATTC" at 3..8 and "CTGCAG" (PstI) at 11..16; revcomp of "ATGCA" is "TGCAT"
        rec = SequenceRecord.from_str("DNA1", "CCCATGCATGGG")
        # Search only reverse complement for "ATGCA" -> revcomp is "TGCAT" at 5..9
        hits_rc = search_records([rec], "ATGCA", mode="exact", search_forward=False, search_revcomp=True)
        self.assertEqual(len(hits_rc), 1)
        self.assertEqual(hits_rc[0].strand, "-")
        self.assertEqual((hits_rc[0].ungapped_start, hits_rc[0].ungapped_end), (5, 9))

        # IUPAC search: "GGWCC" matches "GGACC" and "GGTCC"
        rec2 = SequenceRecord.from_str("DNA2", "AAAGGACCTTTGGTCCTTT")
        hits_iupac = search_records([rec2], "GGWCC", mode="iupac", search_forward=True, search_revcomp=False)
        self.assertEqual([(h.ungapped_start, h.ungapped_end) for h in hits_iupac], [(4, 8), (12, 16)])

    def test_regex_forward_and_revcomp_and_invalid_syntax(self) -> None:
        # Target has "ATG" + 3 bases + "TAA" on forward strand, and revcomp of "GGG..CCC"
        rec = SequenceRecord.from_str("Reg1", "CCATGAAATAA")
        hits_fwd = search_records([rec], r"ATG.{3}TAA", mode="regex", search_forward=True, search_revcomp=False)
        self.assertEqual(len(hits_fwd), 1)
        self.assertEqual((hits_fwd[0].ungapped_start, hits_fwd[0].ungapped_end), (3, 11))

        # Search revcomp for "TTATTTCAT" (revcomp of "ATGAAATAA") using regex
        hits_rc = search_records([rec], r"TTA.{3}CAT", mode="regex", search_forward=False, search_revcomp=True)
        self.assertEqual(len(hits_rc), 1)
        self.assertEqual(hits_rc[0].strand, "-")
        self.assertEqual((hits_rc[0].ungapped_start, hits_rc[0].ungapped_end), (3, 11))

        # Regex is NOT mixed with IUPAC (W is literal W, not [AT])
        self.assertEqual(search_records([rec], "ATW", mode="regex"), [])

        # Invalid regex raises ValueError cleanly
        with self.assertRaises(ValueError):
            search_records([rec], "[unclosed", mode="regex")

    def test_selected_scope_and_circular_wrap_origin(self) -> None:
        r0 = SequenceRecord.from_str("First", "AAACCCGGG")
        r1 = SequenceRecord.from_str("Second", "TTTCCCAAA")
        hits_sel = search_records([r0, r1], "CCC", mode="exact", target_indices=[1])
        self.assertEqual(len(hits_sel), 1)
        self.assertEqual(hits_sel[0].record_index, 1)

        # Circular sequence with EcoRI ("GAATTC") spanning origin: "TTC...GAA"
        circ = SequenceRecord.from_str("pCirc", "TTCAAAAAAGAA", topology="circular")
        hits_circ = search_records([circ], "GAATTC", mode="exact")
        self.assertEqual(len(hits_circ), 1)
        self.assertTrue(hits_circ[0].wraps_origin)
        self.assertEqual((hits_circ[0].ungapped_start, hits_circ[0].ungapped_end), (10, 3))

    def test_source_wiring_for_main_window_seq_editor_and_find_dialog(self) -> None:
        root = Path(__file__).resolve().parents[1]
        mw_src = (root / "src" / "pybioedit" / "ui_qt" / "main_window.py").read_text(encoding="utf-8")
        self.assertIn("lambda _checked=False: self.open_find_dialog()", mw_src)
        self.assertIn("def open_find_dialog", mw_src)

        se_src = (root / "src" / "pybioedit" / "ui_qt" / "seq_editor_window.py").read_text(encoding="utf-8")
        self.assertIn("def ensure_pos_visible", se_src)
        self.assertIn("from .find_dialog import QtFindDialog", se_src)

        fd_src = (root / "src" / "pybioedit" / "ui_qt" / "find_dialog.py").read_text(encoding="utf-8")
        self.assertIn("self.selected_only_chk.setChecked(True)", fd_src)
        self.assertIn("def find_previous", fd_src)
        self.assertIn("def find_next", fd_src)

    def test_live_qt_find_dialog_navigation_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.find_dialog import QtFindDialog

        app = QApplication.instance() or QApplication([])
        recs = [
            SequenceRecord.from_str("Seq1", "AAAGAATTCGGGGAATTC"),
            SequenceRecord.from_str("Seq2", "TTTGAATTCAAA"),
        ]
        visited = []
        dlg = QtFindDialog(
            get_records=lambda: recs,
            get_selected_indices=lambda: [0],
            get_seq_type=lambda: "DNA",
            on_navigate=lambda m, i, t: visited.append((m.record_index, m.ungapped_start, i, t)),
            allow_scope_toggle=True,
        )
        # Defaults: Exact mode, Selected sequences only
        self.assertEqual(dlg.mode_cb.currentData(), "exact")
        self.assertTrue(dlg.selected_only_chk.isChecked())

        dlg.query_ed.setText("GAATTC")
        dlg.find_next()
        dlg.find_next()
        dlg.find_previous()
        self.assertEqual(visited, [(0, 4, 0, 2), (0, 13, 1, 2), (0, 4, 0, 2)])
        dlg.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
