"""Tests for Qt Parity Step 3: AnnotationDialog, VariantCallerDialog, and SortedSixFrameWindow."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest


class TestQtParityStep3(unittest.TestCase):
    def test_qt_step3_classes_defined(self) -> None:
        qt_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt"
        expected = {
            "annotation_dialog.py": {"QtAnnotationDialog"},
            "seq_editor_window.py": {"QtSequenceEditorWindow"},
            "trace_window.py": {"QtVariantCallerDialog", "QtChromatogramWindow"},
            "six_frame_window.py": {"QtSixFrameOptionsDialog", "QtSortedSixFrameWindow"},
        }
        for fname, cls_set in expected.items():
            p = qt_dir / fname
            self.assertTrue(p.is_file(), f"Missing {fname}")
            tree = ast.parse(p.read_text(encoding="utf-8"), filename=fname)
            found = {n.name for n in ast.walk(tree) if isinstance(n, ast.ClassDef)}
            self.assertTrue(cls_set.issubset(found), f"Missing {cls_set - found} in {fname}")

    def test_qt_step3_dialogs_instantiate_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.models import ChromatogramData, SequenceRecord
        from pybioedit.ui_qt.seq_editor_window import QtAnnotationDialog
        from pybioedit.ui_qt.six_frame_window import QtSixFrameOptionsDialog, QtSortedSixFrameWindow
        from pybioedit.ui_qt.trace_window import QtVariantCallerDialog

        app = QApplication.instance() or QApplication([])
        rec = SequenceRecord.from_str("ORF_Test", "ATG" + "GCT" * 60 + "TAA")
        chrom = ChromatogramData(
            name="T1",
            traces={"A": [10, 90], "C": [10, 20], "G": [10, 20], "T": [10, 20]},
            bases=["A"],
            peak_locs=[1],
            qualities=[35],
        )
        d1 = QtAnnotationDialog(len(rec.seq))
        d2 = QtVariantCallerDialog(chrom, reference_records=[rec])
        d3 = QtSixFrameOptionsDialog(rec.name)
        d4 = QtSortedSixFrameWindow(rec, min_nt_length=90)
        for w in (d1, d2, d3, d4):
            w.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
