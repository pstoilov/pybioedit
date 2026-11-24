"""Tests for Tabler icon helper and responsive overflow toolbar manager."""

from __future__ import annotations

import unittest

from pybioedit.ui.toolbar_icons import TABLER_ICON_SPECS, CompactToolbarManager


class TestTablerToolbar(unittest.TestCase):
    def test_tabler_icon_specs_and_overflow_reflow(self) -> None:
        self.assertIn("zoom-in", TABLER_ICON_SPECS)
        self.assertIn("git-merge", TABLER_ICON_SPECS)
        try:
            import tkinter as tk
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        try:
            mgr = CompactToolbarManager(root, ui_scale=1.0, auto_hidpi=False)
            for i in range(12):
                mgr.add_action(f"Action_{i}", lambda: None, tabler_icon="plus", min_width_px=90)
            mgr.frame.update_idletasks()
            mgr.frame.pack_propagate(False)
            mgr.frame.configure(width=220)
            mgr.frame.update_idletasks()
            mgr.reflow(max_width=220)
            self.assertGreater(len(mgr.overflow_items), 0)
        finally:
            try:
                root.update_idletasks()
                root.quit()
                root.destroy()
            except tk.TclError:
                pass


if __name__ == "__main__":
    unittest.main()
