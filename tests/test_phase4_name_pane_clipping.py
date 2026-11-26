"""Regression test ensuring sequence names fit within name_col_w without overflowing into the sequence canvas."""

from __future__ import annotations

import unittest

from pybioedit.models import SequenceRecord


class TestNamePaneClipping(unittest.TestCase):
    def test_long_sequence_name_is_truncated_to_pixel_width(self) -> None:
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
            long_name = "Very_Long_Sequence_Identifier_That_Should_Not_Overflow_Into_Alignment_Grid_1234567890"
            rec = SequenceRecord.from_str(long_name, "ACGTACGTACGTACGT")
            session = PyBioEditSession(root=root)
            win = session.new_window(records=[rec], load_demo=False)
            win.name_col_w = 120
            win.update_idletasks()
            win.redraw()

            ui_font = ("TkDefaultFont", 9)
            fobj = tkfont.Font(root=win.canvas, font=ui_font)
            max_px = float(win.name_col_w) - 14.0
            clipped = win._truncate_text_to_px(long_name, ui_font, max_px)
            self.assertTrue(clipped.endswith("…"))
            self.assertLessEqual(fobj.measure(clipped), max_px + 0.5)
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
