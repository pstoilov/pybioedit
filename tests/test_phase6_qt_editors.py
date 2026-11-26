"""Tests for Phase 4 PySide6 secondary editors (Sequence Editor, Plasmid Map, Chromatogram Trace)."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest


class TestQtEditorsPhase4(unittest.TestCase):
    def test_qt_editor_modules_define_expected_window_classes(self) -> None:
        qt_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt"
        expected = {
            "seq_editor_window.py": "QtSequenceEditorWindow",
            "plasmid_map_window.py": "QtPlasmidMapWindow",
            "trace_window.py": "QtChromatogramWindow",
        }
        for fname, cls_name in expected.items():
            path = qt_dir / fname
            self.assertTrue(path.is_file(), f"Missing {fname}")
            tree = ast.parse(path.read_text(encoding="utf-8"), filename=fname)
            classes = {n.name for n in ast.walk(tree) if isinstance(n, ast.ClassDef)}
            self.assertIn(cls_name, classes)

    def test_qt_secondary_windows_instantiate_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.models import ChromatogramData, SequenceRecord
        from pybioedit.ui_qt.plasmid_map_window import QtPlasmidMapWindow
        from pybioedit.ui_qt.seq_editor_window import QtSequenceEditorWindow
        from pybioedit.ui_qt.trace_window import QtChromatogramWindow

        app = QApplication.instance() or QApplication([])
        rec = SequenceRecord.from_str("pTest", "GAATTCACGTACGTACGT", topology="circular")
        chrom = ChromatogramData(
            name="T1",
            traces={"A": [10, 90], "C": [10, 20], "G": [10, 20], "T": [10, 20]},
            bases=["A"],
            peak_locs=[1],
            qualities=[35],
        )
        ed = QtSequenceEditorWindow(rec)
        pm = QtPlasmidMapWindow(rec)
        tr = QtChromatogramWindow(chrom)
        for w in (ed, pm, tr):
            w.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
