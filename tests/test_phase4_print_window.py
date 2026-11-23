"""Headless Tk integration test for Step 2: SequencePrintExportWindow & feature visibility toggle."""

from __future__ import annotations

import unittest

from pybioedit.models import SequenceAnnotation, SequenceRecord


class TestSequencePrintExportWindow(unittest.TestCase):
    def test_print_export_window_feature_hiding_does_not_delete_annotations(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.ui.sequence_print_window import SequencePrintExportWindow
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        win = None
        try:
            rec = SequenceRecord.from_str(
                "Construct1",
                "ACGTACGTAC" * 10,
                annotations=[
                    SequenceAnnotation(label="F1", name="F1", start=1, end=20, category="CDS"),
                    SequenceAnnotation(label="F2", name="F2", start=25, end=50, category="CDS"),
                ],
            )
            win = SequencePrintExportWindow(root, record=rec)
            win.update_idletasks()
            win.hidden_indices = {1}
            win.orientation_var.set("landscape")
            win.adjust_zoom(0.15)
            opts = win.build_graphic_options()
            self.assertEqual(opts.hidden_annotation_indices, {1})
            self.assertEqual(len(rec.annotations), 2)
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
