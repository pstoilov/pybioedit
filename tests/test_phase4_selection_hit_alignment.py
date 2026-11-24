"""Regression tests for sequence selection in seq_editor_window and column hit-testing in main_window."""

from __future__ import annotations

import unittest

from pybioedit.models import SequenceRecord


class TestSelectionHitAlignment(unittest.TestCase):
    def test_seq_editor_click_selects_expected_base_and_drag_selects_range(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.ui.seq_editor_window import SequenceEditorWindow
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        win = None
        try:
            rec = SequenceRecord.from_str("SeqEditTest", "ACGTACGTACGTACGTACGT")
            win = SequenceEditorWindow(root, record=rec, seq_type="DNA")
            win.update_idletasks()
            win.redraw()
            self.assertTrue(win._line_layouts)
            lay0 = win._line_layouts[0]
            mid_y = (lay0["seq_y0"] + lay0["seq_y1"]) / 2.0
            eff_cw = getattr(win, "_eff_char_w", float(win.char_w))

            # Click on index 2 ('G')
            x_idx2 = win._base_x_on_line(2) + eff_cw * 0.4
            ev_down = tk.Event()
            ev_down.x = int(x_idx2)
            ev_down.y = int(mid_y)
            ev_down.state = 0
            win._on_mouse_down(ev_down)
            self.assertEqual(win.cursor_pos, 2)

            # Drag to index 5 ('A') -> selection (2, 5)
            x_idx5 = win._base_x_on_line(5) + eff_cw * 0.4
            ev_drag = tk.Event()
            ev_drag.x = int(x_idx5)
            ev_drag.y = int(mid_y)
            ev_drag.state = 0x0100
            win._on_mouse_drag(ev_drag)
            self.assertEqual(win.selection, (2, 5))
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
