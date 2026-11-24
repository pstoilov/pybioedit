"""GUI integration tests for Step 2: ContigAssemblyDialog & alignment integration."""

from __future__ import annotations

import unittest

from pybioedit.models import SequenceRecord


class TestContigAssemblyDialog(unittest.TestCase):
    def test_dialog_assembles_reads_and_sends_alignment_plus_consensus(self) -> None:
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
        try:
            shared = "ATGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
            r1 = SequenceRecord.from_str("Read1", "CCCC" + shared)
            r2 = SequenceRecord.from_str("Read2", shared + "GGGG")
            session = PyBioEditSession(root=root)
            main_win = session.new_window(records=[r1, r2], load_demo=False)
            main_win.update_idletasks()

            dlg = main_win.open_contig_assembler([r1, r2])
            dlg.min_overlap_var.set("20")
            dlg.min_identity_var.set("0.90")
            dlg.consensus_thresh_var.set("0.50")
            res = dlg.run_assembly()
            self.assertEqual(len(res.contigs), 1)

            before_n = len(main_win.records)
            dlg.send_selected_contig_to_alignment()
            self.assertEqual(len(main_win.records), before_n + 3)
            self.assertEqual(main_win.records[-1].name, "Contig_1_Consensus")
        finally:
            for w in (dlg, main_win):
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
