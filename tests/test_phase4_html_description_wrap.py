"""Tests for HTML sanitization and line wrapping of SnapGene/sequence descriptions in export."""

from __future__ import annotations

import unittest

from pybioedit.io import (
    PageSetup,
    SequenceGraphicOptions,
    render_annotated_sequence_svg,
    sanitize_description_text,
    wrap_description_lines,
)
from pybioedit.models import SequenceRecord


class TestHtmlDescriptionSanitizationAndWrap(unittest.TestCase):
    def test_html_tags_stripped_and_wrapped_within_box(self) -> None:
        raw_desc = (
            "<html><body>Standard <i>E. coli</i> vector with a multiple cloning site "
            "(MCS) for DNA cloning. The MCS is reversed in pUC19.</body></html>"
        )
        clean = sanitize_description_text(raw_desc)
        self.assertNotIn("<html>", clean)
        self.assertNotIn("<body>", clean)
        self.assertNotIn("<i>", clean)
        self.assertNotIn("</i>", clean)
        self.assertIn("E. coli", clean)

        wrapped = wrap_description_lines(raw_desc, max_width_pt=260.0, font_size=9.0)
        self.assertGreater(len(wrapped), 1)
        for line in wrapped:
            self.assertLessEqual(len(line), 60)

        rec = SequenceRecord.from_str("pUC18", "ACGTACGTAC" * 10, description=raw_desc)
        svg = render_annotated_sequence_svg(rec, options=SequenceGraphicOptions(), page=PageSetup())
        self.assertNotIn("&lt;html&gt;", svg)
        self.assertNotIn("<html>", svg)
        self.assertIn("E. coli", svg)


if __name__ == "__main__":
    unittest.main()
