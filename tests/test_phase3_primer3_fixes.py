"""Tests for Primer3 probe output extraction."""

from __future__ import annotations

import unittest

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


if __name__ == "__main__":
    unittest.main()
