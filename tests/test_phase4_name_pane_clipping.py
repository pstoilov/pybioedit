"""Regression test ensuring sequence names in the alignment window do not overflow into the sequence canvas."""

from __future__ import annotations

import unittest

from pybioedit.models import SequenceRecord


class TestNamePaneClipping(unittest.TestCase):
    def test_long_sequence_name_is_truncated_to_fit_name_col_w(self) -> None:
        try:
            import tkinter as tk
            import tkinter.font as tkfont
            from pybioedit.ui.main_window import PyBioEditSession
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        win = None
        try:
            long_name = "Very_Long_Sequence_Identifier_That_Should_Never_Overflow_Into_Canvas_1234567890"
            rec = SequenceRecord.from_str(long_name, "ACGTACGTACGTACGT")
            session = PyBioEditSession(root=root)
            win = session.new_window(records=[rec], load_demo=False)
            win.name_col_w = 140
            win.update_idletasks()
            win.redraw()

            font_obj = tkfont.Font(root=win.canvas, font=("TkDefaultFont", 9))
            fitted = win._fit_text_to_width(long_name, font_obj, max(24.0, win.name_col_w - 16.0))
            self.assertTrue(fitted.endswith("…"))
            self.assertLessEqual(font_obj.measure(fitted), win.name_col_w - 16.0)
        finally:
            if win is not None:
                try:
                    win.withdraw()
                    win.update_idletasks()
                    win.destroy()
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
