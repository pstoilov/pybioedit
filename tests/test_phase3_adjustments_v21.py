"""Tests for v21 adjustments: Probe GC column in Primer3 results."""

from __future__ import annotations

import unittest

from pybioedit.tools.primer3_config import PRIMER3_RESULT_COLUMNS, extract_primers_from_primer3_dict


class TestPhase3AdjustmentsV21(unittest.TestCase):
    def test_probe_gc_column_present_and_populated(self) -> None:
        self.assertIn("Probe GC", PRIMER3_RESULT_COLUMNS)
        gc_idx = PRIMER3_RESULT_COLUMNS.index("Probe GC")
        mock_out = {
            "PRIMER_LEFT_0": "1,18",
            "PRIMER_RIGHT_0": "80,18",
            "PRIMER_INTERNAL_0": "30,20",
            "PRIMER_LEFT_0_SEQUENCE": "ATGGTGCATCTGACTCCT",
            "PRIMER_RIGHT_0_SEQUENCE": "TCACCACCAACTTCATCC",
            "PRIMER_INTERNAL_0_SEQUENCE": "TGCCCTGTGGGGCAAGGTGA",
            "PRIMER_LEFT_0_TM": "59.5",
            "PRIMER_RIGHT_0_TM": "59.8",
            "PRIMER_INTERNAL_0_TM": "66.0",
            "PRIMER_INTERNAL_0_GC_PERCENT": "60.0",
            "PRIMER_PAIR_0_PRODUCT_SIZE": "97",
        }
        _, rows = extract_primers_from_primer3_dict(mock_out, "GeneA", num_return=1)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0][gc_idx], "60.0%")


if __name__ == "__main__":
    unittest.main()
