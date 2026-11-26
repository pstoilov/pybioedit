"""Headless unit tests for AlignmentController (zero Tk dependency)."""

from __future__ import annotations

import unittest

from pybioedit.controllers import AlignmentController
from pybioedit.models import SequenceRecord


class TestAlignmentControllerHeadless(unittest.TestCase):
    def test_insert_delete_slide_and_undo_redo(self) -> None:
        r1 = SequenceRecord.from_str("Seq1", "ACGT")
        r2 = SequenceRecord.from_str("Seq2", "TGCA")
        ctrl = AlignmentController([r1, r2])

        ctrl.cursor_row = 0
        ctrl.cursor_col = 2
        self.assertTrue(ctrl.insert_char("A", overwrite=False))
        self.assertEqual(ctrl.records[0].sequence_str, "ACAGT")
        self.assertEqual(ctrl.cursor_col, 3)

        self.assertTrue(ctrl.insert_char("T", overwrite=True))
        self.assertEqual(ctrl.records[0].sequence_str, "ACATT")

        self.assertTrue(ctrl.delete_char(backspace=True))
        self.assertEqual(ctrl.records[0].sequence_str, "ACATT"[:3] + "ACATT"[4:])

        self.assertTrue(ctrl.slide_row(0, 1, 2))
        self.assertEqual(ctrl.records[0].sequence_str[:3], "A--")
        self.assertTrue(ctrl.slide_row(0, 1, -1))
        self.assertEqual(ctrl.records[0].sequence_str[:2], "A-")

        # Undo back to original
        while ctrl.undo():
            pass
        self.assertEqual(ctrl.records[0].sequence_str, "ACGT")
        # Redo one step
        self.assertTrue(ctrl.redo())
        self.assertEqual(ctrl.records[0].sequence_str, "ACAGT")

    def test_block_selection_cut_paste_and_sequence_clipboard(self) -> None:
        r1 = SequenceRecord.from_str("S1", "AAACCC")
        r2 = SequenceRecord.from_str("S2", "GGGTTT")
        ctrl = AlignmentController([r1, r2])

        ctrl.cursor_row = 0
        ctrl.cursor_col = 1
        ctrl.extend_block_selection(1, 2)
        self.assertEqual(ctrl.normalized_block_selection(), (0, 1, 1, 3))
        self.assertEqual(ctrl.extract_fragment_text(), "AAC\nGGT")

        cut = ctrl.cut_fragment_text()
        self.assertEqual(cut, "AAC\nGGT")
        self.assertEqual(ctrl.records[0].sequence_str, "ACC")
        self.assertEqual(ctrl.records[1].sequence_str, "GTT")

        ctrl.cursor_row = 0
        ctrl.cursor_col = 1
        self.assertTrue(ctrl.paste_fragment_text("NN\nMM", overwrite=False))
        self.assertEqual(ctrl.records[0].sequence_str, "ANNCC")
        self.assertEqual(ctrl.records[1].sequence_str, "GMMTT")

        # FASTA copy/paste & lock protection
        ctrl.select_all_sequences()
        fasta = ctrl.copy_selected_fasta()
        self.assertIn(">S1", fasta)
        self.assertIn(">S2", fasta)

        ctrl.toggle_lock([0])
        self.assertTrue(ctrl.records[0].locked)
        removed = ctrl.delete_selected_sequences()
        self.assertEqual(removed, 1)
        self.assertEqual(len(ctrl.records), 1)
        self.assertEqual(ctrl.records[0].name, "S1")

        added = ctrl.paste_fasta_records(">S3\nACGT\n")
        self.assertEqual(added, 1)
        self.assertEqual([r.name for r in ctrl.records], ["S1", "S3"])
        self.assertTrue(ctrl.reorder_sequence(1, 0))
        self.assertEqual([r.name for r in ctrl.records], ["S3", "S1"])


if __name__ == "__main__":
    unittest.main()
