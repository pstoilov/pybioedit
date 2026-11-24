"""GUI integration tests for ContigAssemblyDialog sending contigs to a New Alignment window."""

from __future__ import annotations

import unittest

from pybioedit.models import SequenceRecord


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


class TestContigAssemblyDialog(unittest.TestCase):
    def test_dialog_assembles_reads_with_strand_suffixes_and_opens_new_alignment(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.ui.main_window import PyBioEditSession
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        dlg = None
        main_win = None
        new_win = None
        try:
            bases_cycle = "ACGTACGTATGCGATCGATCGTTAGCTAGCTAGGCTAGCTACGATCGATCGTAGCTAGCTAGCATCGATCGATGCTAGCTAGCATCGATCGTAGCTAG"
            full_target = bases_cycle[:80]
            r1 = SequenceRecord.from_str("Read_Plus", full_target[:55])
            r2 = SequenceRecord.from_str("Read_Minus", _revcomp(full_target[25:]))

            session = PyBioEditSession(root=root)
            main_win = session.new_window(records=[r1, r2], load_demo=False)
            main_win.update_idletasks()
            orig_main_count = len(main_win.records)

            dlg = main_win.open_contig_assembler([r1, r2])
            dlg.min_overlap_var.set("20")
            dlg.min_identity_var.set("0.90")
            dlg.consensus_thresh_var.set("0.50")
            res = dlg.run_assembly()
            self.assertEqual(len(res.contigs), 1)
            names = [r.name for r in res.contigs[0].read_records]
            self.assertIn("Read_Plus+", names)
            self.assertIn("Read_Minus-", names)

            new_win = dlg.send_selected_contig_to_new_alignment()
            self.assertIsNotNone(new_win)
            self.assertIsNot(new_win, main_win)
            # Original main window stays untouched
            self.assertEqual(len(main_win.records), orig_main_count)
            assert new_win is not None
            self.assertEqual(len(new_win.records), 3)
            self.assertEqual(new_win.records[-1].name, "Contig_1_Consensus")
        finally:
            for w in (new_win, dlg, main_win):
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
