"""Tests for v21 adjustments: Probe GC column, chunk-of-10 resize, feature selection & list."""

from __future__ import annotations

import unittest

from pybioedit.models import SequenceAnnotation, SequenceRecord
from pybioedit.tools.primer3_config import PRIMER3_RESULT_COLUMNS, extract_primers_from_primer3_dict


class TestPhase3AdjustmentsV21(unittest.TestCase):
    def test_probe_gc_column_present_and_populated(self) -> None:
        self.assertIn("Probe GC", PRIMER3_RESULT_COLUMNS)
        gc_idx = PRIMER3_RESULT_COLUMNS.index("Probe GC")
        mock_out = {
            "PRIMER_LEFT_0": "1,18",
            "PRIMER_RIGHT_0": "80,18",
            "PRIMER_INTERNAL_0": "30,20",
            "PRIMER_LEFT_0_SEQUENCE": "ATGGTGCATCTGACTCCT",
            "PRIMER_RIGHT_0_SEQUENCE": "TCACCACCAACTTCATCC",
            "PRIMER_INTERNAL_0_SEQUENCE": "TGCCCTGTGGGGCAAGGTGA",
            "PRIMER_LEFT_0_TM": "59.5",
            "PRIMER_RIGHT_0_TM": "59.8",
            "PRIMER_INTERNAL_0_TM": "66.0",
            "PRIMER_INTERNAL_0_GC_PERCENT": "60.0",
            "PRIMER_PAIR_0_PRODUCT_SIZE": "97",
        }
        _, rows = extract_primers_from_primer3_dict(mock_out, "GeneA", num_return=1)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0][gc_idx], "60.0%")

    def test_editor_chunk_of_10_feature_selection_and_feature_list_window(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.ui.seq_editor_window import SequenceEditorWindow
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        try:
            rec = SequenceRecord.from_str(
                "GeneB",
                "ACGTACGTAC" * 12,
                annotations=[
                    SequenceAnnotation(label="Feat1", name="Feat1", start=11, end=25, category="CDS")
                ],
            )
            ed = SequenceEditorWindow(root, record=rec, seq_type="DNA")
            ed.update_idletasks()
            rpl = ed._effective_residues_per_line()
            self.assertEqual(rpl % 10, 0)

            ed.select_feature_sequence(0)
            self.assertEqual(ed.selection, (10, 24))

            f_win = ed.open_features_list_window()
            f_win.update_idletasks()
            self.assertTrue(f_win.winfo_exists())
            f_win.destroy()
            ed.destroy()
        finally:
            root.destroy()


if __name__ == "__main__":
    unittest.main()
