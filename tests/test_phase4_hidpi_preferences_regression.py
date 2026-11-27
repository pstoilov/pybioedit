"""Regression tests for Preferences UI scale, Base Font Size application, and visible footer buttons."""

from __future__ import annotations

import unittest

from pybioedit.config.preferences import UserPreferences
from pybioedit.models import SequenceRecord


def _extract_canvas_font_sizes(canvas, tkfont_mod) -> set[int]:
    sizes: set[int] = set()
    for item in canvas.find_all():
        if canvas.type(item) != "text":
            continue
        raw = canvas.itemcget(item, "font")
        if not raw:
            continue
        # Check configured font size (immune to OS DPI/fontconfig rounding of .actual("size"))
        try:
            fobj = tkfont_mod.Font(root=canvas, font=raw)
            sizes.add(abs(int(fobj.cget("size"))))
        except Exception:
            pass
        for tok in str(raw).split():
            try:
                sizes.add(abs(int(tok)))
            except ValueError:
                pass
    return sizes


class TestHiDpiPreferencesRegression(unittest.TestCase):
    def test_preferences_ui_scale_base_font_size_and_visible_buttons(self) -> None:
        try:
            import tkinter as tk
            import tkinter.font as tkfont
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
            win.geometry("900x500")
            win.update()
            win.redraw()

            sizes_before = _extract_canvas_font_sizes(win.canvas, tkfont)
            self.assertIn(10, sizes_before, f"Expected font size 10 in {sizes_before}")

            dlg = PreferencesDialog(win, session.preferences, on_apply=session.apply_preferences)
            dlg.update()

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
            win.update()

            sizes_after = _extract_canvas_font_sizes(win.canvas, tkfont)
            self.assertIn(16, sizes_after, f"Expected font size 16 in {sizes_after}")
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
