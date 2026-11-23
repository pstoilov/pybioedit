"""Tests for multi-page pagination across SVG, PDF, and PNG sequence exports."""

from __future__ import annotations

import unittest

from pybioedit.io import (
    PageSetup,
    SequenceGraphicOptions,
    compute_page_count,
    render_annotated_sequence_pdf_bytes,
    render_annotated_sequence_png_bytes,
    render_annotated_sequence_svg_pages,
)
from pybioedit.models import SequenceRecord


class TestMultiPageSequenceExport(unittest.TestCase):
    def test_multipage_pdf_svg_and_png_generation(self) -> None:
        long_rec = SequenceRecord.from_str("LongConstruct", "ACGTACGTAC" * 90)  # 900 nt
        opts = SequenceGraphicOptions(residues_per_line=50, size_scale=1.2)
        pg_multi = PageSetup(preset="US Letter", orientation="portrait", fit_to_page=False, dpi=72)

        n_pages = compute_page_count(long_rec, options=opts, page=pg_multi)
        self.assertGreater(n_pages, 1)

        svg_pages = render_annotated_sequence_svg_pages(long_rec, options=opts, page=pg_multi)
        self.assertEqual(len(svg_pages), n_pages)
        self.assertIn(f"Page 1 of {n_pages}", svg_pages[0])

        pdf_b = render_annotated_sequence_pdf_bytes(long_rec, options=opts, page=pg_multi)
        self.assertTrue(pdf_b.startswith(b"%PDF-1.4"))
        self.assertIn(f"/Count {n_pages}".encode("ascii"), pdf_b)

        png_single = render_annotated_sequence_png_bytes(
            long_rec, options=opts, page=PageSetup(preset="US Letter", fit_to_page=True, dpi=72)
        )
        png_multi = render_annotated_sequence_png_bytes(long_rec, options=opts, page=pg_multi)
        self.assertGreater(len(png_multi), len(png_single))


if __name__ == "__main__":
    unittest.main()
