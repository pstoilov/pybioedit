"""Tests for full bounding-box containment, per-page separation, and feature label contrast."""

from __future__ import annotations

import unittest

from pybioedit.io import (
    PageSetup,
    SequenceGraphicOptions,
    compute_page_count,
    render_annotated_sequence_svg,
    render_annotated_sequence_svg_pages,
)
from pybioedit.io.sequence_export import _build_sequence_scene, _contrast_text_hex
from pybioedit.models import SequenceAnnotation, SequenceRecord


class TestBoxContainmentAndContrast(unittest.TestCase):
    def test_contrast_text_switches_for_white_and_light_backgrounds(self) -> None:
        self.assertEqual(_contrast_text_hex("#ffffff"), "#111111")
        self.assertEqual(_contrast_text_hex("#fff59d"), "#111111")
        self.assertEqual(_contrast_text_hex("#1565c0"), "#ffffff")

    def test_scene_bounds_and_multipage_line_separation(self) -> None:
        rec = SequenceRecord.from_str(
            "PlasmidBoxTest",
            "ACGTACGTAC" * 120,  # 1200 nt
            annotations=[
                SequenceAnnotation(
                    label="WhiteFeat",
                    name="WhiteFeat",
                    start=1,
                    end=30,
                    category="CDS",
                    color="#ffffff",
                )
            ],
        )
        opts = SequenceGraphicOptions(residues_per_line=50)
        scene = _build_sequence_scene(rec, opts)
        for x, y, w, h, _f, _s, _sw in scene.rects:
            self.assertGreaterEqual(x, 0.0)
            self.assertLessEqual(x + w, scene.width + 1e-6)
            self.assertGreaterEqual(y, 0.0)
            self.assertLessEqual(y + h, scene.height + 1e-6)

        pg_multi = PageSetup(preset="US Letter", orientation="portrait", fit_to_page=False)
        n_pages = compute_page_count(rec, options=opts, page=pg_multi)
        self.assertGreater(n_pages, 1)
        pages = render_annotated_sequence_svg_pages(rec, options=opts, page=pg_multi)
        self.assertEqual(len(pages), n_pages)

        svg_single = render_annotated_sequence_svg(rec, options=opts, page=pg_multi)
        self.assertTrue(svg_single.startswith("<svg "))


if __name__ == "__main__":
    unittest.main()
