"""Tests for Sanger trace base-call changing and adding uncalled bases."""

from __future__ import annotations

import unittest

from pybioedit.models import ChromatogramData


class TestTraceBaseEditing(unittest.TestCase):
    def _sample_chrom(self) -> ChromatogramData:
        return ChromatogramData(
            name="Trace1",
            traces={
                "A": [5, 120, 10, 5, 8, 160, 5, 5],
                "C": [5, 5, 15, 140, 10, 5, 5, 5],
                "G": [5, 5, 5, 10, 130, 5, 5, 5],
                "T": [5, 5, 5, 5, 5, 10, 110, 5],
            },
            bases=["A", "C", "G", "T"],
            peak_locs=[1, 3, 4, 6],
            qualities=[35, 30, 32, 28],
        )

    def test_change_base_call_and_add_uncalled_base(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.ui.trace_window import ChromatogramWindow
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        win = None
        try:
            chrom = self._sample_chrom()
            win = ChromatogramWindow(root, chrom=chrom)
            win.update_idletasks()

            # Change base at peak 1 ('C') to 'T'
            win.selected_peak = 1
            self.assertTrue(win.change_base_call("T", 1))
            self.assertEqual(win.chrom.bases[1], "T")
            self.assertIn(1, win.chrom.edited_indices)

            # Add missed base at sample 5 (dominant channel around sample 5 is 'A' at sample 5)
            ins_idx = win.add_base_at_sample(5, "AUTO")
            self.assertEqual(ins_idx, 3)
            self.assertEqual(win.chrom.bases[3], "A")
            self.assertEqual(len(win.chrom.bases), 5)
            self.assertEqual(len(win.chrom.peak_locs), 5)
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
