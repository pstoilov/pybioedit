"""Tests for v93 Sanger trace theme-aware base colors and edited-base color scheme compliance."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

from pybioedit.config.preferences import UserPreferences
from pybioedit.ui_qt.icons import is_dark_ui_theme


class TestQtTraceBaseColorsV93(unittest.TestCase):
    def test_is_dark_ui_theme_deterministic_for_known_themes(self) -> None:
        self.assertFalse(is_dark_ui_theme("Classic Light"))
        self.assertFalse(is_dark_ui_theme("High Contrast"))
        self.assertTrue(is_dark_ui_theme("BioEdit Dark"))

    def test_trace_canvas_uses_resolved_nuc_colors_and_does_not_override_edited_pen(self) -> None:
        tw_path = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt" / "trace_window.py"
        src = tw_path.read_text(encoding="utf-8")
        self.assertIn("self.preferences.resolved_nuc_colors()", src)
        self.assertNotIn("painter.setPen(edited_pen)", src)
        self.assertNotIn("edited_pen =", src)

    def test_resolved_nuc_colors_change_with_theme_and_scheme(self) -> None:
        light_prefs = UserPreferences(ui_theme="Classic Light", nuc_scheme="ABI Sanger")
        dark_prefs = UserPreferences(ui_theme="BioEdit Dark", nuc_scheme="ABI Sanger")
        soft_prefs = UserPreferences(ui_theme="BioEdit Dark", nuc_scheme="Dark Mode Soft")

        self.assertEqual(light_prefs.resolved_nuc_colors()["G"][1], "#212121")
        self.assertEqual(dark_prefs.resolved_nuc_colors()["G"][1], "#ffd740")
        self.assertEqual(soft_prefs.resolved_nuc_colors()["G"][1], "#ffd54f")

    def test_live_trace_window_theme_switch_and_base_edit_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.io.trace_io import build_demo_chromatogram
        from pybioedit.ui_qt.trace_window import QtChromatogramWindow

        app = QApplication.instance() or QApplication([])
        chrom = build_demo_chromatogram()
        light_prefs = UserPreferences(ui_theme="Classic Light", nuc_scheme="ABI Sanger")
        dark_prefs = UserPreferences(ui_theme="BioEdit Dark", nuc_scheme="ABI Sanger")

        win = QtChromatogramWindow(chrom, preferences=light_prefs)
        win.controller.change_base_call("G", peak_idx=0)
        self.assertIn(0, win.controller.chrom.edited_indices)
        win.canvas.repaint()

        win.refresh_icons(dark_prefs)
        self.assertEqual(win.canvas.preferences.ui_theme, "BioEdit Dark")
        win.canvas.repaint()

        win.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
