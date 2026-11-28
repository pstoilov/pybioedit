"""Tests for v78 dark theme sequence contrast and dark DNA/AA color schemes."""

from __future__ import annotations

from pathlib import Path
import unittest

from pybioedit.config.preferences import UserPreferences
from pybioedit.config.themes import AA_COLOR_SCHEMES, NUC_COLOR_SCHEMES, UI_THEMES


def _luma(hex_col: str) -> float:
    s = hex_col.strip().lstrip("#")
    r, g, b = int(s[0:2], 16), int(s[2:4], 16), int(s[4:6], 16)
    return 0.299 * r + 0.587 * g + 0.114 * b


class TestQtDarkThemeV78(unittest.TestCase):
    def test_dark_color_schemes_exist_for_dna_and_aa(self) -> None:
        for scheme in ("Dark Mode Neon", "Dark Mode Soft"):
            self.assertIn(scheme, NUC_COLOR_SCHEMES)
            self.assertLess(_luma(NUC_COLOR_SCHEMES[scheme]["A"][0]), 80.0)
            self.assertGreater(_luma(NUC_COLOR_SCHEMES[scheme]["A"][1]), 140.0)

        for scheme in ("Dark Mode ClustalX", "Dark Mode Hydrophobicity"):
            self.assertIn(scheme, AA_COLOR_SCHEMES)
            self.assertLess(_luma(AA_COLOR_SCHEMES[scheme]["A"][0]), 80.0)
            self.assertGreater(_luma(AA_COLOR_SCHEMES[scheme]["A"][1]), 140.0)

    def test_bioedit_dark_auto_resolves_dark_dna_and_aa_palettes(self) -> None:
        prefs = UserPreferences(ui_theme="BioEdit Dark")
        nuc = prefs.resolved_nuc_colors()
        aa = prefs.resolved_aa_colors()
        self.assertLess(_luma(nuc["A"][0]), 80.0)
        self.assertLess(_luma(aa["A"][0]), 80.0)

        dark_ui = UI_THEMES["BioEdit Dark"]
        self.assertGreater(abs(_luma(dark_ui["name_fg"]) - _luma(dark_ui["name_bg"])), 140.0)

    def test_qt_canvases_use_theme_background_and_name_fg(self) -> None:
        qt_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt"
        ac_src = (qt_dir / "alignment_canvas.py").read_text(encoding="utf-8")
        se_src = (qt_dir / "seq_editor_window.py").read_text(encoding="utf-8")
        self.assertIn('ui_theme["name_fg"]', ac_src)
        self.assertIn('ui_theme["canvas_bg"]', ac_src)
        self.assertIn('ui_theme["canvas_bg"]', se_src)
        self.assertNotIn('white_col = QColor("#ffffff")', ac_src)
        self.assertNotIn('white_col = QColor("#ffffff")', se_src)


if __name__ == "__main__":
    unittest.main()
