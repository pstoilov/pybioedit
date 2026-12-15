"""Tests for Qt Parity Step 1: Main Alignment Window & Canvas parity features."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest


class TestQtParityStep1(unittest.TestCase):
    def test_qt_main_window_and_canvas_define_parity_methods(self) -> None:
        qt_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt"
        mw_tree = ast.parse((qt_dir / "main_window.py").read_text(encoding="utf-8"))
        mw_methods = {n.name for n in ast.walk(mw_tree) if isinstance(n, ast.FunctionDef)}
        for expected in (
            "strip_all_gap_columns",
            "pad_all_sequences",
            "transform_selected",
            "dna_rna_convert",
            "translate_alignment",
            "sort_by_name",
            "sort_by_cursor_col",
            "run_local_aligner",
            "open_entropy_plot",
            "export_alignment_svg",
            "_show_sequence_context_menu",
        ):
            self.assertIn(expected, mw_methods)

        ac_tree = ast.parse((qt_dir / "alignment_canvas.py").read_text(encoding="utf-8"))
        ac_methods = {n.name for n in ast.walk(ac_tree) if isinstance(n, ast.FunctionDef)}
        for expected in ("mouseMoveEvent", "mouseReleaseEvent", "_pos_to_row_col"):
            self.assertIn(expected, ac_methods)

    def test_qt_parity_ops_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.models import SequenceRecord
        from pybioedit.ui_qt.main_window import QtMainWindow

        app = QApplication.instance() or QApplication([])
        win = QtMainWindow(
            records=[
                SequenceRecord.from_str("B_seq", "A-CG"),
                SequenceRecord.from_str("A_seq", "A-GT"),
            ]
        )
        win.strip_all_gap_columns()
        self.assertEqual(win.controller.records[0].sequence_str, "ACG")
        win.sort_by_name()
        self.assertEqual(win.controller.records[0].name, "A_seq")
        win.canvas.shade_mode = "Dots"
        win.canvas.viewport().update()
        win.controller.mark_clean()
        win.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
