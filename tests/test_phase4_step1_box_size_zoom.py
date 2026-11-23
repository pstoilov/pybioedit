"""Tests for Step 1: sequence box width wrapping, separate Size vs Zoom, and label collision avoidance."""

from __future__ import annotations

import unittest

from pybioedit.io import PageSetup, SequenceGraphicOptions, compute_box_residues_per_line, render_annotated_sequence_svg
from pybioedit.models import SequenceAnnotation, SequenceRecord


class TestPrintExportStep1(unittest.TestCase):
    def test_box_width_controls_chunk_of_10_wrap(self) -> None:
        narrow_rpl = compute_box_residues_per_line(220.0, char_w=11.0, block_size=10, block_gap=10.0)
        wide_rpl = compute_box_residues_per_line(700.0, char_w=11.0, block_size=10, block_gap=10.0)
        self.assertEqual(narrow_rpl % 10, 0)
        self.assertEqual(wide_rpl % 10, 0)
        self.assertGreater(wide_rpl, narrow_rpl)

    def test_size_scale_changes_metrics_and_svg_avoids_tiny_annotation_label_overlap(self) -> None:
        rec = SequenceRecord.from_str(
            "TestSeq",
            "ACGTACGTAC" * 10,
            annotations=[
                SequenceAnnotation(
                    label="VeryLongFeatureLabelThatExceedsSmallBox",
                    name="F1",
                    start=1,
                    end=6,
                    category="CDS",
                    color="#1565c0",
                )
            ],
        )
        small_opts = SequenceGraphicOptions(residues_per_line=50, size_scale=0.8)
        large_opts = SequenceGraphicOptions(residues_per_line=50, size_scale=1.5)
        self.assertLess(small_opts.scaled_metrics()["font_sz"], large_opts.scaled_metrics()["font_sz"])

        svg = render_annotated_sequence_svg(rec, options=small_opts, page=PageSetup())
        self.assertNotIn("VeryLongFeatureLabelThatExceedsSmallBox", svg)


if __name__ == "__main__":
    unittest.main()
