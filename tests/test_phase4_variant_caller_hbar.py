"""Tests for VariantCallerDialog horizontal scrollbar on the sequence alignment box."""

from __future__ import annotations

import unittest

from pybioedit.models import ChromatogramData, SequenceRecord


class TestVariantCallerHbar(unittest.TestCase):
    def test_variant_caller_has_horizontal_scrollbar_for_alignment(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.ui.main_window import PyBioEditSession
            from pybioedit.ui.trace_window import ChromatogramWindow, VariantCallerDialog
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        dlg = None
        twin = None
        main_win = None
        try:
            ref = SequenceRecord.from_str("RefSeq", "ACGTACGTAC" * 30)
            session = PyBioEditSession(root=root)
            main_win = session.new_window(records=[ref], load_demo=False)
            main_win.update_idletasks()

            chrom = ChromatogramData(
                name="Sample1",
                traces={
                    "A": [10, 100] * 150,
                    "C": [10, 100] * 150,
                    "G": [10, 100] * 150,
                    "T": [10, 100] * 150,
                },
                bases=["A", "C", "G", "T"] * 75,
                peak_locs=[1 + 2 * i for i in range(300)],
                qualities=[35] * 300,
            )
            twin = ChromatogramWindow(main_win, chrom=chrom)
            twin.update_idletasks()
            dlg = VariantCallerDialog(twin)
            dlg.update_idletasks()
            self.assertTrue(hasattr(dlg, "aln_hbar"))
            self.assertEqual(str(dlg.aln_hbar.cget("orient")), "horizontal")
        finally:
            for w in (dlg, twin, main_win):
                if w is not None:
                    try:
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
