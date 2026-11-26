"""GUI tests for Step 2: UCSC ToolParameterDialog single-field region, 0-based checkbox, and track search."""

from __future__ import annotations

import unittest


class TestUcscDialogStep2(unittest.TestCase):
    def test_ucsc_dialog_region_zero_based_and_track_search_selection(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.ui.tool_dialogs import ToolParameterDialog
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        dlg = None
        try:
            dlg = ToolParameterDialog(
                root,
                tool_id="ucsc_api",
                title="UCSC Genome Browser",
                records=[],
            )
            dlg.update_idletasks()

            # Single-field region and 0-based toggle
            dlg._vars["genome"].set("hg38")
            dlg._vars["region"].set("chr17:7,668,402-7,687,550")
            dlg._vars["is_zero_based"].set(True)

            # Mock /list/tracks response and filter/add track
            sample_payload = {
                "hg38": {
                    "ncbiRefSeq": {
                        "shortLabel": "NCBI RefSeq",
                        "longLabel": "NCBI RefSeq genes",
                        "group": "genes",
                        "type": "genePred",
                    },
                    "cpgIslandExt": {
                        "shortLabel": "CpG Islands",
                        "longLabel": "CpG Islands track",
                        "group": "regulation",
                        "type": "bed 4",
                    },
                }
            }
            loaded = dlg.load_ucsc_tracks(fetcher=lambda _u, _t: sample_payload, sync=True)
            self.assertEqual(len(loaded), 2)

            dlg._ucsc_track_filter_var.set("cpg")
            dlg._filter_ucsc_tracks()
            self.assertEqual(len(dlg._ucsc_filtered_tracks), 1)
            self.assertEqual(dlg._ucsc_filtered_tracks[0].track_id, "cpgIslandExt")

            dlg._ucsc_avail_listbox.selection_set(0)
            dlg._add_selected_available_ucsc_tracks()
            self.assertEqual(dlg._ucsc_selected_tracks, ["ncbiRefSeq", "cpgIslandExt"])

            dlg._on_submit()
            self.assertIsNotNone(dlg.result_spec)
            assert dlg.result_spec is not None
            self.assertEqual(dlg.result_spec.params["genome"], "hg38")
            self.assertEqual(dlg.result_spec.params["region"], "chr17:7,668,402-7,687,550")
            self.assertTrue(dlg.result_spec.params["is_zero_based"])
            self.assertEqual(dlg.result_spec.params["tracks"], ["ncbiRefSeq", "cpgIslandExt"])
        finally:
            if dlg is not None:
                try:
                    if dlg.winfo_exists():
                        dlg.destroy()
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
