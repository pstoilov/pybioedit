"""Regression tests for Preferences UI scale, Base Font Size application, and visible footer buttons."""

from __future__ import annotations

import unittest

from pybioedit.config.preferences import UserPreferences
from pybioedit.models import SequenceRecord


class TestHiDpiPreferencesRegression(unittest.TestCase):
    def test_preferences_ui_scale_base_font_size_and_visible_buttons(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.ui.main_window import PyBioEditSession
            from pybioedit.ui.preferences_dialog import PreferencesDialog
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        win = None
        dlg = None
        try:
            rec = SequenceRecord.from_str("Seq1", "ACGTACGTACGTACGT")
            session = PyBioEditSession(root=root)
            session.preferences = UserPreferences(font_size=10, ui_scale=1.0, auto_hidpi=False)
            win = session.new_window(records=[rec], load_demo=False)
            win.update_idletasks()
            win.redraw()

            canvas_texts_before = [
                win.canvas.itemcget(item, "font")
                for item in win.canvas.find_all()
                if win.canvas.type(item) == "text"
            ]
            self.assertTrue(any(" 10 " in f" {f} " for f in canvas_texts_before))

            dlg = PreferencesDialog(win, session.preferences, on_apply=session.apply_preferences)
            dlg.update_idletasks()

            # Verify UI scale variable exists and buttons are packed inside dialog
            dlg.ui_scale_var.set(1.25)
            dlg.auto_hidpi_var.set(False)
            dlg.font_size_var.set(16)

            btn_labels = []
            def _collect_btns(w):
                for ch in w.winfo_children():
                    if str(ch.winfo_class()) in ("TButton", "Button"):
                        btn_labels.append(str(ch.cget("text")))
                    _collect_btns(ch)
            _collect_btns(dlg)
            self.assertIn("Save & Apply", btn_labels)
            self.assertIn("Cancel", btn_labels)
            self.assertIn("Reset All Defaults", btn_labels)

            # Apply updated preferences via session
            updated = session.preferences.clone()
            updated.font_size = 16
            updated.ui_scale = 1.25
            updated.auto_hidpi = False
            session.apply_preferences(updated)
            win.update_idletasks()

            canvas_texts_after = [
                win.canvas.itemcget(item, "font")
                for item in win.canvas.find_all()
                if win.canvas.type(item) == "text"
            ]
            self.assertTrue(any(" 16 " in f" {f} " for f in canvas_texts_after))
        finally:
            for w in (dlg, win):
                if w is not None:
                    try:
                        if w.winfo_exists():
                            w.withdraw()
                            w.update_idletasks()
                            w.destroy()
                    except tk.TclError:
                        pass
            try:
                root.update_idletasks()
                root.quit()
                root.destroy()
            except tk.TclError:
                pass


if __name__ == "__main__":
    unittest.main()
