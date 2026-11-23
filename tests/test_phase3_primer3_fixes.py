"""Tests for Primer3 probe output, cross-canvas primer visibility, selective set apply, and exports."""

from __future__ import annotations

import unittest

from pybioedit.models import SequenceRecord
from pybioedit.tools.primer3_config import PRIMER3_RESULT_COLUMNS, extract_primers_from_primer3_dict


class TestPrimer3OutputAndExportFixes(unittest.TestCase):
    def test_probe_sequence_span_and_tm_in_results(self) -> None:
        mock_out = {
            "PRIMER_LEFT_0": "2,20",
            "PRIMER_RIGHT_0": "90,20",
            "PRIMER_INTERNAL_0": "35,22",
            "PRIMER_LEFT_0_SEQUENCE": "ATGGTGCATCTGACTCCTGA",
            "PRIMER_RIGHT_0_SEQUENCE": "TCACCACCAACTTCATCCAC",
            "PRIMER_INTERNAL_0_SEQUENCE": "TGCCCTGTGGGGCAAGGTGAAC",
            "PRIMER_LEFT_0_TM": "60.1",
            "PRIMER_RIGHT_0_TM": "59.9",
            "PRIMER_INTERNAL_0_TM": "66.5",
            "PRIMER_PAIR_0_PRODUCT_SIZE": "89",
        }
        anns, rows = extract_primers_from_primer3_dict(mock_out, "HBB", num_return=2)
        self.assertEqual(len(rows), 1)
        row = rows[0]
        self.assertEqual(len(row), len(PRIMER3_RESULT_COLUMNS))
        self.assertEqual(row[9], "36..57")
        self.assertEqual(row[10], "TGCCCTGTGGGGCAAGGTGAAC")
        self.assertEqual(row[11], "66.5")
        self.assertTrue(any(a.category == "Probe" for a in anns))
        self.assertTrue(any(a.category == "Primer site" for a in anns))

    def test_selective_set_filtering_and_sequence_record_building(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.tools.base import ToolJobResult, ToolJobSpec
            from pybioedit.ui.tool_dialogs import ToolJobRunnerDialog
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        try:
            from pybioedit.config.preferences import UserPreferences
            from pybioedit.tools import Primer3Tool

            rec = SequenceRecord.from_str("HBB", "ATG" * 40)
            mock_out = {
                "PRIMER_LEFT_0": "1,18",
                "PRIMER_RIGHT_0": "80,18",
                "PRIMER_INTERNAL_0": "30,20",
                "PRIMER_LEFT_0_SEQUENCE": "ATGATGATGATGATGATG",
                "PRIMER_RIGHT_0_SEQUENCE": "CATCATCATCATCATCAT",
                "PRIMER_INTERNAL_0_SEQUENCE": "ATGATGATGATGATGATGAT",
                "PRIMER_LEFT_0_TM": "58.0",
                "PRIMER_RIGHT_0_TM": "58.2",
                "PRIMER_INTERNAL_0_TM": "64.0",
                "PRIMER_PAIR_0_PRODUCT_SIZE": "80",
                "PRIMER_LEFT_1": "5,18",
                "PRIMER_RIGHT_1": "95,18",
                "PRIMER_LEFT_1_SEQUENCE": "TGATGATGATGATGATGA",
                "PRIMER_RIGHT_1_SEQUENCE": "ATCATCATCATCATCATC",
                "PRIMER_LEFT_1_TM": "59.0",
                "PRIMER_RIGHT_1_TM": "59.1",
                "PRIMER_PAIR_1_PRODUCT_SIZE": "91",
            }
            anns, rows = extract_primers_from_primer3_dict(mock_out, "HBB", num_return=2)
            res = ToolJobResult(
                tool_id="primer3_core",
                success=True,
                columns=list(PRIMER3_RESULT_COLUMNS),
                tabular_rows=rows,
                added_annotations={"HBB": anns},
            )
            dlg = ToolJobRunnerDialog(
                root,
                plugin=Primer3Tool(),
                spec=ToolJobSpec(tool_id="primer3_core", records=[rec]),
                preferences=UserPreferences(),
            )
            dlg.job_result = res
            only_set2 = dlg._filter_annotations_by_selected_sets({"HBB": anns}, {2})
            self.assertTrue(all("[Set#2]" in a.notes for a in only_set2["HBB"]))
            exported_recs = dlg._build_primer3_sequence_records(res)
            self.assertEqual(len(exported_recs), 5)
            dlg.destroy()
        finally:
            root.destroy()


if __name__ == "__main__":
    unittest.main()
