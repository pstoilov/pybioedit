"""Tests for Qt Parity Step 2: multi-row block insert/delete, Primer3, Print Export, and stacked feature lanes."""

from __future__ import annotations

import ast
from pathlib import Path
import unittest

from pybioedit.controllers import AlignmentController
from pybioedit.models import SequenceAnnotation, SequenceRecord


class TestQtParityStep2(unittest.TestCase):
    def test_block_selection_insert_and_delete_affect_all_selected_rows(self) -> None:
        r1 = SequenceRecord.from_str("S1", "ACGTACGT")
        r2 = SequenceRecord.from_str("S2", "TGCATGCA")
        r3 = SequenceRecord.from_str("S3", "GGGGGGGG")
        ctrl = AlignmentController([r1, r2, r3])

        ctrl.block_selection = (0, 1, 2, 3)
        ctrl.cursor_row = 0
        ctrl.cursor_col = 2

        self.assertTrue(ctrl.insert_char("-", overwrite=False))
        self.assertEqual(ctrl.records[0].sequence_str, "AC-GTACGT")
        self.assertEqual(ctrl.records[1].sequence_str, "TG-CATGCA")
        self.assertEqual(ctrl.records[2].sequence_str, "GGGGGGGG")

        self.assertTrue(ctrl.delete_char(backspace=False))
        self.assertEqual(ctrl.records[0].sequence_str, "AC-ACGT")
        self.assertEqual(ctrl.records[1].sequence_str, "TG-TGCA")
        self.assertEqual(ctrl.records[2].sequence_str, "GGGGGGGG")

    def test_qt_primer3_and_print_export_modules_exist(self) -> None:
        qt_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt"
        for fname, cls_name in (
            ("primer3_dialog.py", "QtPrimer3Dialog"),
            ("sequence_print_window.py", "QtSequencePrintExportWindow"),
        ):
            p = qt_dir / fname
            self.assertTrue(p.is_file(), f"Missing {fname}")
            tree = ast.parse(p.read_text(encoding="utf-8"), filename=fname)
            classes = {n.name for n in ast.walk(tree) if isinstance(n, ast.ClassDef)}
            self.assertIn(cls_name, classes)

    def test_seq_editor_stacks_overlapping_annotations_into_distinct_lanes(self) -> None:
        qt_se = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt" / "seq_editor_window.py"
        src_txt = qt_se.read_text(encoding="utf-8")
        tree = ast.parse(src_txt)
        fn_node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "_pack_line_annotations")
        ns = {}
        exec(compile(ast.Module(body=[fn_node], type_ignores=[]), "<pack>", "exec"), ns)
        pack = ns["_pack_line_annotations"]

        a1 = SequenceAnnotation(label="F1", name="F1", start=1, end=20, category="CDS")
        a2 = SequenceAnnotation(label="F2", name="F2", start=10, end=30, category="Promoter")
        a3 = SequenceAnnotation(label="F3", name="F3", start=25, end=40, category="Primer")
        placed = pack([a1, a2, a3], 0, 60)
        lanes = {ann.label: lane for lane, _s, _e, _segs, ann in placed}
        self.assertNotEqual(lanes["F1"], lanes["F2"])
        self.assertEqual(lanes["F3"], lanes["F1"])


if __name__ == "__main__":
    unittest.main()
