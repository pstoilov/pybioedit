"""Tests for toggle_translation cursor mapping and codon-preserving edits."""

from __future__ import annotations

import os
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pybioedit.controllers.alignment_controller import AlignmentController
from pybioedit.models.sequence import SequenceRecord


class TestToggleTranslationCodonEdits(unittest.TestCase):
    def test_cursor_maps_nt_to_aa_and_back_to_codon(self) -> None:
        # 6 codons: ATG(M) GCT(A) GCC(A) GCA(A) TTT(F) GGG(G) -> 18 nt
        rec = SequenceRecord.from_str("seq1", "ATGGCTGCCGCATTTGGG")

        # 0-based col 8 (1-based pos 9, 3rd base of codon 3 GCC) -> AA index 2 (1-based pos 3)
        aa_col = rec.toggle_translation(8)
        self.assertEqual(aa_col, 2)
        self.assertEqual(rec.sequence_str, "MAAAFG")

        # AA index 2 -> 0-based NT col 6 (1-based pos 7, start of codon 3 GCC)
        nt_col = rec.toggle_translation(aa_col)
        self.assertEqual(nt_col, 6)
        self.assertEqual(rec.sequence_str, "ATGGCTGCCGCATTTGGG")

        # 0-based col 9 (1-based pos 10, start of codon 4 GCA) -> AA index 3 -> back to 9
        aa_col2 = rec.toggle_translation(9)
        self.assertEqual(aa_col2, 3)
        nt_col2 = rec.toggle_translation(aa_col2)
        self.assertEqual(nt_col2, 9)

    def test_insert_gap_in_protein_toggle_inserts_codon_gap_and_preserves_codons(self) -> None:
        # Synonymous codons: GCT(A), GCC(A), GCA(A), TTC(F), GGG(G)
        ctrl = AlignmentController(records=[SequenceRecord.from_str("seq1", "ATGGCTGCCGCATTCGGG")])
        rec = ctrl.records[0]
        ctrl.cursor_row = 0
        ctrl.cursor_col = 6  # start of GCC (AA index 2)

        ctrl.cursor_col = rec.toggle_translation(ctrl.cursor_col)
        self.assertEqual(ctrl.cursor_col, 2)
        self.assertEqual(rec.sequence_str, "MAAAFG")

        # Insert gap at AA index 2 via controller
        self.assertTrue(ctrl.insert_char("-"))
        self.assertEqual(rec.sequence_str, "MA-AAFG")
        self.assertEqual(ctrl.cursor_col, 3)

        # Toggle back to NT: gap becomes '---', all surrounding synonymous codons preserved
        ctrl.cursor_col = rec.toggle_translation(ctrl.cursor_col)
        self.assertEqual(rec.sequence_str, "ATGGCT---GCCGCATTCGGG")
        self.assertEqual(ctrl.cursor_col, 9)

    def test_slide_row_in_protein_toggle_inserts_and_removes_codon_gaps(self) -> None:
        ctrl = AlignmentController(records=[SequenceRecord.from_str("seq1", "ATGGCTGCCGCATTCGGG")])
        rec = ctrl.records[0]
        rec.toggle_translation(0)

        # Slide right by 2 at AA index 1 -> inserts 2 gaps (6 nt gaps)
        self.assertTrue(ctrl.slide_row(0, 1, 2))
        self.assertEqual(rec.sequence_str, "M--AAAFG")

        # Slide left by 1 at AA index 1 -> removes 1 gap (3 nt gaps)
        self.assertTrue(ctrl.slide_row(0, 1, -1))
        self.assertEqual(rec.sequence_str, "M-AAAFG")

        rec.toggle_translation(0)
        self.assertEqual(rec.sequence_str, "ATG---GCTGCCGCATTCGGG")

    def test_delete_synonymous_amino_acid_deletes_exact_codon(self) -> None:
        # Three synonymous Alanine codons: GCT, GCC, GCA
        ctrl = AlignmentController(records=[SequenceRecord.from_str("seq1", "ATGGCTGCCGCATTT")])
        rec = ctrl.records[0]
        ctrl.cursor_row = 0
        ctrl.cursor_col = 6  # codon 2 = GCC

        ctrl.cursor_col = rec.toggle_translation(ctrl.cursor_col)
        self.assertEqual(ctrl.cursor_col, 2)
        self.assertEqual(rec.sequence_str, "MAAAF")

        # Delete middle 'A' (index 2 -> GCC)
        self.assertTrue(ctrl.delete_char(backspace=False))
        self.assertEqual(rec.sequence_str, "MAAF")

        # Toggle back: GCC is gone; GCT and GCA are both preserved!
        ctrl.cursor_col = rec.toggle_translation(ctrl.cursor_col)
        self.assertEqual(rec.sequence_str, "ATGGCTGCATTT")
        self.assertEqual(ctrl.cursor_col, 6)

    def test_delete_existing_codon_gap_in_protein_toggle(self) -> None:
        ctrl = AlignmentController(records=[SequenceRecord.from_str("seq1", "ATGGCT---GCATTC")])
        rec = ctrl.records[0]
        ctrl.cursor_row = 0
        ctrl.cursor_col = 6  # codon gap '---' -> AA index 2

        ctrl.cursor_col = rec.toggle_translation(ctrl.cursor_col)
        self.assertEqual(ctrl.cursor_col, 2)
        self.assertEqual(rec.sequence_str, "MA-AF")

        # Backspace from col 3 deletes the '-' at index 2
        ctrl.cursor_col = 3
        self.assertTrue(ctrl.delete_char(backspace=True))
        self.assertEqual(rec.sequence_str, "MAAF")
        self.assertEqual(ctrl.cursor_col, 2)

        ctrl.cursor_col = rec.toggle_translation(ctrl.cursor_col)
        self.assertEqual(rec.sequence_str, "ATGGCTGCATTC")
        self.assertEqual(ctrl.cursor_col, 6)

    def test_direct_seq_mutation_fallback_preserves_codons_and_remainder(self) -> None:
        # 10 nt: ATG(M) TTC(F) GGG(G) + trailing 'A'
        rec = SequenceRecord.from_str("seq1", "ATGTTCGGGA")
        rec.toggle_translation(0)
        self.assertEqual(rec.sequence_str, "MFG")

        # Direct mutation bypassing controller helpers
        rec.seq.insert(1, "-")
        rec.toggle_translation(0)
        self.assertEqual(rec.sequence_str, "ATG---TTCGGGA")

        # Direct deletion of 'F'
        rec.toggle_translation(0)
        rec.seq.pop(2)  # remove 'F' from M-FG -> M-G
        rec.toggle_translation(0)
        self.assertEqual(rec.sequence_str, "ATG---GGGA")

    def test_degap_and_undo_in_protein_toggle(self) -> None:
        ctrl = AlignmentController(records=[SequenceRecord.from_str("seq1", "ATG---GCC---TTC")])
        rec = ctrl.records[0]
        ctrl.cursor_row = 0
        rec.toggle_translation(0)
        self.assertEqual(rec.sequence_str, "M-A-F")

        mods, removed = ctrl.degap_selected_sequences()
        self.assertEqual((mods, removed), (1, 2))
        self.assertEqual(rec.sequence_str, "MAF")

        # Undo restores both gaps and codon mapping
        self.assertTrue(ctrl.undo())
        self.assertEqual(ctrl.records[0].sequence_str, "M-A-F")
        ctrl.records[0].toggle_translation(0)
        self.assertEqual(ctrl.records[0].sequence_str, "ATG---GCC---TTC")

    def test_main_window_toggle_selected_translation_updates_cursor_col(self) -> None:
        try:
            from PySide6.QtWidgets import QApplication
            from pybioedit.ui_qt.main_window import QtBioEditMainWindow
        except ImportError:
            self.skipTest("PySide6 not installed")

        app = QApplication.instance() or QApplication([])
        rec = SequenceRecord.from_str("seq1", "ATGGCTGCCGCATTCGGG")
        win = QtBioEditMainWindow(records=[rec])
        try:
            win.controller.cursor_row = 0
            win.controller.cursor_col = 9  # 1-based pos 10 (codon 3 = GCA)
            win.controller.selected_rows = {0}

            win.toggle_selected_translation()
            self.assertEqual(win.controller.cursor_col, 3)
            self.assertEqual(win.controller.records[0].sequence_str, "MAAAFG")

            # Insert gap at AA col 3, then toggle back -> cursor at NT col 12, gap is '---'
            self.assertTrue(win.controller.insert_char("-"))
            self.assertEqual(win.controller.cursor_col, 4)
            win.toggle_selected_translation()
            self.assertEqual(win.controller.cursor_col, 12)
            self.assertEqual(win.controller.records[0].sequence_str, "ATGGCTGCC---GCATTCGGG")
        finally:
            win.close()
            app.processEvents()


if __name__ == "__main__":
    unittest.main()
