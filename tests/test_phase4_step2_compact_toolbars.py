"""Tests for Step 2: icon-only Tabler toolbars and full spillover across all windows."""

from __future__ import annotations

import unittest

from pybioedit.models import ChromatogramData, SequenceRecord


class TestStep2CompactToolbars(unittest.TestCase):
    def test_icon_only_buttons_and_radio_combobox_spillover_across_windows(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.ui.main_window import PyBioEditSession
            from pybioedit.ui.toolbar_icons import CompactToolbarManager
            from pybioedit.ui.trace_window import ChromatogramWindow
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        wins = []
        try:
            rec = SequenceRecord.from_str("Seq1", "ACGTACGTACGTACGTACGT")
            session = PyBioEditSession(root=root)
            main_w = session.new_window(records=[rec], load_demo=False)
            wins.append(main_w)
            main_w.update_idletasks()
            self.assertIsInstance(main_w.toolbar_mgr, CompactToolbarManager)

            # Icon-only buttons should have empty text
            action_entries = [e for e in main_w.toolbar_mgr._entries if e["kind"] == "action"]
            self.assertTrue(action_entries)
            self.assertEqual(str(action_entries[0]["widget"].cget("text")), "")

            # Narrow reflow should spill radio groups & comboboxes into overflow_items
            main_w.toolbar_mgr.reflow(max_width=240)
            self.assertIn("Mode", main_w.toolbar_mgr.overflow_items)
            self.assertIn("Shading Mode", main_w.toolbar_mgr.overflow_items)

            # Contig, Print, Sequence Editor, and Trace windows all have CompactToolbarManager
            contig_w = main_w.open_contig_assembler([rec])
            wins.append(contig_w)
            self.assertIsInstance(contig_w.toolbar_mgr, CompactToolbarManager)
            contig_w.toolbar_mgr.reflow(max_width=200)
            self.assertIn("Allow Reverse Complement", contig_w.toolbar_mgr.overflow_items)

            print_w = main_w.open_sequence_print_export(0)
            self.assertIsNotNone(print_w)
            assert print_w is not None
            wins.append(print_w)
            self.assertIsInstance(print_w.toolbar_mgr, CompactToolbarManager)
            print_w.toolbar_mgr.reflow(max_width=200)
            self.assertIn("Page Preset", print_w.toolbar_mgr.overflow_items)

            ed_w = main_w.open_sequence_editor(0)
            self.assertIsNotNone(ed_w)
            assert ed_w is not None
            wins.append(ed_w)
            self.assertIsInstance(ed_w.toolbar_mgr, CompactToolbarManager)
            ed_w.toolbar_mgr.reflow(max_width=200)
            self.assertIn("Sequence Type", ed_w.toolbar_mgr.overflow_items)

            chrom = ChromatogramData(
                name="T1",
                traces={"A": [10, 80], "C": [10, 20], "G": [10, 20], "T": [10, 20]},
                bases=["A"],
                peak_locs=[1],
                qualities=[30],
            )
            tr_w = ChromatogramWindow(main_w, chrom=chrom)
            wins.append(tr_w)
            self.assertIsInstance(tr_w.toolbar_mgr, CompactToolbarManager)
            tr_w.toolbar_mgr.reflow(max_width=200)
            self.assertIn("Channel T", tr_w.toolbar_mgr.overflow_items)
        finally:
            for w in reversed(wins):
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
