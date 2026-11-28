"""Tests for v83 sequence feature tracks in Qt Primer3 Main tab canvas."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest


class TestQtPrimer3FeaturesV83(unittest.TestCase):
    def test_primer3_selector_renders_annotations_and_supports_feature_dblclick(self) -> None:
        p3_path = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt" / "primer3_dialog.py"
        src = p3_path.read_text(encoding="utf-8")
        self.assertIn("_pack_line_annotations", src)
        tree = ast.parse(src, filename="primer3_dialog.py")
        methods = {n.name for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}
        self.assertIn("_hit_test_annotation", methods)
        self.assertIn("mouseDoubleClickEvent", methods)

    def test_primer3_main_tab_instantiates_with_annotated_record_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.models import SequenceAnnotation, SequenceRecord
        from pybioedit.tools.primer3_config import Primer3Config
        from pybioedit.ui_qt.primer3_dialog import QtPrimer3MainTab

        app = QApplication.instance() or QApplication([])
        rec = SequenceRecord.from_str("Seq1", "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG")
        rec.annotations.append(
            SequenceAnnotation(label="Exon1", name="Exon1", start=1, end=18, category="Exon")
        )
        tab = QtPrimer3MainTab(rec, Primer3Config())
        tab.resize(700, 400)
        tab.seq_canvas.repaint()
        self.assertEqual(len(tab.seq_canvas.record.annotations), 1)
        tab.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
