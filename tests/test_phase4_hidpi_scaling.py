"""Tests for HiDPI display scale detection and Tk font/scaling application."""

from __future__ import annotations

import os
import unittest
from unittest.mock import patch

from pybioedit.config.hidpi import resolve_effective_scale
from pybioedit.ui.tk_hidpi import apply_hidpi_scaling
from pybioedit.config.preferences import UserPreferences


class TestHiDpiScaling(unittest.TestCase):
    def test_detect_scale_from_env_and_preferences(self) -> None:
        with patch.dict(os.environ, {"PYBIOEDIT_UI_SCALE": "1.5"}, clear=False):
            self.assertAlmostEqual(resolve_effective_scale(1.0, auto_hidpi=True), 1.5)

        with patch.dict(os.environ, {"PYBIOEDIT_UI_SCALE": "", "GDK_SCALE": "2"}, clear=False):
            self.assertAlmostEqual(resolve_effective_scale(1.0, auto_hidpi=True), 2.0)
            self.assertAlmostEqual(resolve_effective_scale(1.25, auto_hidpi=False), 1.25)

        prefs = UserPreferences.from_dict({"ui_scale": 1.75, "auto_hidpi": False})
        self.assertAlmostEqual(prefs.ui_scale, 1.75)
        self.assertFalse(prefs.auto_hidpi)

    def test_apply_hidpi_scaling_updates_named_font_size(self) -> None:
        try:
            import tkinter as tk
            import tkinter.font as tkfont
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        try:
            fobj = tkfont.nametofont("TkDefaultFont", root=root)
            orig_abs = abs(int(fobj.cget("size"))) or 10
            apply_hidpi_scaling(root, ui_scale=1.5, auto_hidpi=False)
            scaled_abs = abs(int(fobj.cget("size")))
            self.assertGreaterEqual(scaled_abs, max(orig_abs + 1, int(round(orig_abs * 1.4))))
            # Reset back to 1.0 cleanly
            apply_hidpi_scaling(root, ui_scale=1.0, auto_hidpi=False)
        finally:
            try:
                root.update_idletasks()
                root.quit()
                root.destroy()
            except tk.TclError:
                pass


if __name__ == "__main__":
    unittest.main()
