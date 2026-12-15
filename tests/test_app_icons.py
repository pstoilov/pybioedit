"""Tests for PyBioEdit Concept 2B application & browser extension icon assets."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import struct
import unittest

REPO_ROOT = Path(__file__).resolve().parents[1]


def _png_dimensions(path: Path) -> tuple[int, int]:
    data = path.read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n", f"{path} is not a valid PNG"
    w, h = struct.unpack(">II", data[16:24])
    return w, h


class TestAppIcons(unittest.TestCase):
    def test_master_and_platform_icons_exist_and_are_valid(self) -> None:
        app_master = REPO_ROOT / "packaging/icons/pybioedit_app_master.png"
        ext_master = REPO_ROOT / "packaging/icons/pybioedit_ext_master.png"
        runtime_png = REPO_ROOT / "src/pybioedit/assets/pybioedit.png"
        win_ico = REPO_ROOT / "packaging/icons/pybioedit.ico"
        mac_icns = REPO_ROOT / "packaging/icons/pybioedit.icns"

        self.assertEqual(_png_dimensions(app_master), (1024, 1024))
        self.assertEqual(_png_dimensions(ext_master), (1024, 1024))
        self.assertEqual(_png_dimensions(runtime_png), (256, 256))

        ico_bytes = win_ico.read_bytes()
        resv, typ, count = struct.unpack("<HHH", ico_bytes[:6])
        self.assertEqual((resv, typ), (0, 1))
        self.assertGreaterEqual(count, 6)

        icns_bytes = mac_icns.read_bytes()
        self.assertEqual(icns_bytes[:4], b"icns")
        self.assertGreater(len(icns_bytes), 10_000)

    def test_browser_extension_icons_match_expected_sizes(self) -> None:
        for sz in (16, 32, 48, 128):
            p = REPO_ROOT / f"browser-extension/icons/icon{sz}.png"
            self.assertTrue(p.is_file(), f"Missing {p}")
            self.assertEqual(_png_dimensions(p), (sz, sz))

    def test_icons_module_and_pyproject_expose_app_icon(self) -> None:
        from pybioedit.ui_qt.icons import get_app_icon_path

        icon_path = get_app_icon_path()
        self.assertIsNotNone(icon_path)
        self.assertTrue(icon_path.is_file())

        pyproj = (REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8")
        self.assertIn("assets/*.png", pyproj)

        gen_script = REPO_ROOT / "scripts/generate_app_icons.py"
        ast.parse(gen_script.read_text(encoding="utf-8"), filename=str(gen_script))

    def test_live_qt_app_icon_loads_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.icons import get_app_icon

        app = QApplication.instance() or QApplication([])
        self.assertIsNotNone(app)
        icon = get_app_icon()
        self.assertFalse(icon.isNull())


if __name__ == "__main__":
    unittest.main()
