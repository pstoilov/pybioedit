"""Headless unit tests for SequenceEditorController and TraceController (zero Tk dependency)."""

from __future__ import annotations

import unittest

from pybioedit.controllers import SequenceEditorController, TraceController
from pybioedit.models import ChromatogramData, SequenceAnnotation, SequenceRecord


class TestEditorAndTraceControllersHeadless(unittest.TestCase):
    def test_sequence_editor_controller_edit_search_annotations_and_undo(self) -> None:
        rec = SequenceRecord.from_str("pTest", "ACGTACGT")
        ctrl = SequenceEditorController(rec)

        ctrl.cursor_pos = 4
        self.assertTrue(ctrl.insert_text("TT", overwrite=False))
        self.assertEqual(ctrl.record.sequence_str, "ACGTTTACGT")

        found = ctrl.find_motif("TTAC")
        self.assertEqual(found, (4, 7))
        cut = ctrl.cut_selection_text()
        self.assertEqual(cut, "TTAC")
        self.assertEqual(ctrl.record.sequence_str, "ACGTGT")

        ann = SequenceAnnotation(label="Prom", name="Promoter", start=1, end=4, category="Promoter")
        idx = ctrl.add_annotation(ann)
        self.assertEqual(idx, 0)
        self.assertEqual(len(ctrl.record.annotations), 1)
        self.assertTrue(ctrl.delete_annotation(0))
        self.assertEqual(len(ctrl.record.annotations), 0)

        self.assertTrue(ctrl.undo())
        self.assertEqual(len(ctrl.record.annotations), 1)
        self.assertTrue(ctrl.redo())
        self.assertEqual(len(ctrl.record.annotations), 0)

    def test_trace_controller_base_editing_trim_and_revcomp(self) -> None:
        chrom = ChromatogramData(
            name="Read1",
            traces={
                "A": [5, 90, 5, 10, 5],
                "C": [5, 10, 85, 10, 5],
                "G": [5, 10, 5, 95, 5],
                "T": [5, 10, 5, 10, 80],
            },
            bases=["A", "G"],
            peak_locs=[1, 3],
            qualities=[35, 35],
        )
        ctrl = TraceController(chrom)

        ins_idx = ctrl.add_base_at_sample(2, "AUTO")
        self.assertEqual(ins_idx, 1)
        self.assertEqual("".join(ctrl.chrom.bases), "ACG")

        self.assertTrue(ctrl.change_base_call("T", peak_idx=1))
        self.assertEqual("".join(ctrl.chrom.bases), "ATG")

        ctrl.reverse_complement()
        self.assertEqual("".join(ctrl.chrom.bases), "CAT")

        ctrl.selected_peak = 0
        self.assertTrue(ctrl.delete_selected_peak())
        self.assertEqual("".join(ctrl.chrom.bases), "AT")

        rec = ctrl.to_sequence_record(trimmed=False)
        self.assertEqual(rec.sequence_str, "AT")


if __name__ == "__main__":
    unittest.main()
