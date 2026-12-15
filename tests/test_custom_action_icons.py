"""Tests for custom 24x24 theme-aware SVG action icons and icons.py registry."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest
import xml.etree.ElementTree as ET

from pybioedit.ui_qt.icons import (
    CUSTOM_SVG_ICONS,
    QT_ICON_MAP,
    get_custom_svg_icon_path,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


class TestCustomActionIcons(unittest.TestCase):
    def test_all_custom_svg_icons_exist_and_are_valid_24x24_current_color(self) -> None:
        self.assertGreaterEqual(len(CUSTOM_SVG_ICONS), 12)
        for key, filename in CUSTOM_SVG_ICONS.items():
            svg_path = get_custom_svg_icon_path(key)
            self.assertIsNotNone(svg_path, f"Missing SVG path for {key}")
            assert svg_path is not None
            self.assertEqual(svg_path.name, filename)
            raw = svg_path.read_text(encoding="utf-8")
            self.assertIn("currentColor", raw, f"{filename} must use currentColor for theme tinting")
            root = ET.fromstring(raw)
            self.assertTrue(root.tag.endswith("svg"))
            self.assertEqual(root.attrib.get("viewBox"), "0 0 24 24", f"{filename} viewBox must be 0 0 24 24")

    def test_common_main_window_action_keys_are_mapped(self) -> None:
        expected_keys = (
            "file.new",
            "file.open",
            "file.save",
            "file.export",
            "edit.undo",
            "edit.redo",
            "edit.cut",
            "edit.copy_frag",
            "edit.paste_frag",
            "edit.cut_seq",
            "edit.copy",
            "edit.paste",
            "edit.find",
            "edit.delete",
            "edit.lock",
            "edit.degap",
            "seq.revcomp",
            "seq.reverse",
            "seq.toggle_trans",
            "seq.edit",
            "seq.map",
            "seq.primers",
            "tool.trace",
            "tool.contig",
            "tool.viennarna",
            "tool.digest",
            "tool.variants",
            "view.zoom_in",
            "view.zoom_out",
            "app.preferences",
        )
        for key in expected_keys:
            self.assertTrue(
                key in CUSTOM_SVG_ICONS or key in QT_ICON_MAP,
                f"Action key {key!r} is missing from both CUSTOM_SVG_ICONS and QT_ICON_MAP",
            )

    def test_live_qt_custom_svg_icons_render_light_and_dark_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.icons import get_qicon

        app = QApplication.instance() or QApplication([])
        self.assertIsNotNone(app)
        for theme in ("Classic Light", "BioEdit Dark"):
            for key in CUSTOM_SVG_ICONS:
                icon = get_qicon(key, theme_name=theme)
                self.assertFalse(icon.isNull(), f"Failed to render custom SVG icon for {key} ({theme})")


    def test_tools_menu_and_windows_wire_custom_svg_icon_keys(self) -> None:
        mw_src = (REPO_ROOT / "src/pybioedit/ui_qt/main_window.py").read_text(encoding="utf-8")
        for needle in (
            'icon_key="tool.blast"',
            'icon_key="tool.digest"',
            'icon_key="tool.viennarna"',
            '_ic("tool.viennarna")',
            '_ic("tool.digest")',
        ):
            self.assertIn(needle, mw_src, f"Expected {needle} in main_window.py")

        pm_src = (REPO_ROOT / "src/pybioedit/ui_qt/plasmid_map_window.py").read_text(encoding="utf-8")
        self.assertIn('get_qicon("tool.digest"', pm_src)

        tw_src = (REPO_ROOT / "src/pybioedit/ui_qt/trace_window.py").read_text(encoding="utf-8")
        self.assertIn('("seq.revcomp", "RevComp Trace"', tw_src)

        se_src = (REPO_ROOT / "src/pybioedit/ui_qt/seq_editor_window.py").read_text(encoding="utf-8")
        self.assertIn('self._theme_icon("edit.find")', se_src)

if __name__ == "__main__":
    unittest.main()
