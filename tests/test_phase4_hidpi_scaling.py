"""Tests for HiDPI display scale detection and preferences."""

from __future__ import annotations

import os
import unittest
from unittest.mock import patch

from pybioedit.config.hidpi import resolve_effective_scale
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


if __name__ == "__main__":
    unittest.main()
