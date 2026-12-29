"""Tests for v85 dark-theme compliance across all Qt windows and consistent Insert/Overwrite cursors."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest


class TestQtThemeAndCursorV85(unittest.TestCase):
    def test_all_qt_canvases_use_theme_canvas_bg(self) -> None:
        qt_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt"
        for fname in (
            "trace_window.py",
            "plasmid_map_window.py",
            "primer3_dialog.py",
            "sequence_print_window.py",
            "alignment_canvas.py",
            "seq_editor_window.py",
            "entropy_dialog.py",
        ):
            src = (qt_dir / fname).read_text(encoding="utf-8")
            self.assertIn('ui_theme["canvas_bg"]', src, f"{fname} must use ui_theme['canvas_bg']")

        tr_src = (qt_dir / "trace_window.py").read_text(encoding="utf-8")
        self.assertIn("DARK_TRACE_COLORS", tr_src)
        self.assertIn("is_dark_ui_theme", tr_src)

    def test_insert_and_overwrite_cursor_parity_in_both_canvases(self) -> None:
        qt_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt"
        for fname in ("alignment_canvas.py", "seq_editor_window.py"):
            src = (qt_dir / fname).read_text(encoding="utf-8")
            self.assertIn('self.edit_mode == "overwrite"', src, f"{fname} missing overwrite cursor branch")
            self.assertIn("painter.drawRect(", src, f"{fname} missing block cursor drawRect")
            self.assertIn("painter.drawLine(", src, f"{fname} missing insert vertical line cursor drawLine")
            self.assertIn("Key_Insert", src, f"{fname} missing Insert key toggle")
            tree = ast.parse(src, filename=fname)
            methods = {n.name for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}
            self.assertIn("set_edit_mode", methods)

    def test_dark_theme_and_edit_mode_live_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.config.preferences import UserPreferences
        from pybioedit.io.trace_io import build_demo_chromatogram
        from pybioedit.models import SequenceRecord
        from pybioedit.ui_qt.main_window import QtEntropyPlotDialog, QtMainWindow
        from pybioedit.ui_qt.plasmid_map_window import QtPlasmidMapWindow
        from pybioedit.ui_qt.primer3_dialog import QtPrimer3Dialog
        from pybioedit.ui_qt.seq_editor_window import QtSequenceEditorWindow
        from pybioedit.ui_qt.sequence_print_window import QtSequencePrintExportWindow
        from pybioedit.ui_qt.trace_window import QtChromatogramWindow

        app = QApplication.instance() or QApplication([])
        dark_prefs = UserPreferences(ui_theme="BioEdit Dark")
        rec = SequenceRecord.from_str("Seq1", "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG")

        mw = QtMainWindow(records=[rec], preferences=dark_prefs)
        mw.canvas.set_edit_mode("overwrite")
        self.assertEqual(mw.canvas.edit_mode, "overwrite")
        self.assertEqual(mw.edit_mode_combo.currentText(), "Overwrite")
        mw.canvas.set_edit_mode("insert")
        self.assertEqual(mw.edit_mode_combo.currentText(), "Insert")

        se = QtSequenceEditorWindow(rec, preferences=dark_prefs)
        se.canvas.set_edit_mode("overwrite")
        self.assertEqual(se.canvas.edit_mode, "overwrite")
        self.assertEqual(se.edit_mode_combo.currentText(), "Overwrite")

        tr = QtChromatogramWindow(build_demo_chromatogram(), preferences=dark_prefs)
        self.assertEqual(tr.canvas.preferences.ui_theme, "BioEdit Dark")

        pm = QtPlasmidMapWindow(rec, preferences=dark_prefs)
        self.assertEqual(pm.canvas.preferences.ui_theme, "BioEdit Dark")

        p3 = QtPrimer3Dialog([rec], preferences=dark_prefs)
        self.assertEqual(p3.main_tab.seq_canvas.preferences.ui_theme, "BioEdit Dark")

        pr = QtSequencePrintExportWindow(rec, preferences=dark_prefs)
        self.assertEqual(pr.preview.preferences.ui_theme, "BioEdit Dark")

        ep = QtEntropyPlotDialog([rec], preferences=dark_prefs)
        self.assertEqual(ep.plot_widget.preferences.ui_theme, "BioEdit Dark")

        for w in (mw, se, tr, pm, p3, pr, ep):
            w.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
