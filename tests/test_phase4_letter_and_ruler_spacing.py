"""Tests preventing horizontal letter overlap and ruler/label overlap at reduced font sizes."""

from __future__ import annotations

import unittest

from pybioedit.io import PageSetup, SequenceGraphicOptions, render_annotated_sequence_svg
from pybioedit.io.sequence_export import _build_sequence_scene
from pybioedit.models import SequenceRecord


class TestLetterAndRulerSpacing(unittest.TestCase):
    def test_small_font_scale_keeps_ruler_labels_clear_of_ruler_line(self) -> None:
        rec = SequenceRecord.from_str("RulerTest", "ACGTACGTAC" * 6)
        opts = SequenceGraphicOptions(residues_per_line=50, size_scale=0.6)
        scene = _build_sequence_scene(rec, opts)

        horiz_ys = sorted({
            y0
            for x0, y0, x1, y1, _c, _w, _d in scene.lines
            if abs(y0 - y1) < 1e-6 and x0 >= 25.0 and abs(x1 - x0) > 40
        })
        self.assertGreaterEqual(len(horiz_ys), 2)

        ruler_num_texts = sorted(
            [
                (x, y, fsz, int(txt))
                for x, y, txt, fsz, _col, anc, _b in scene.texts
                if txt.isdigit() and int(txt) % 10 == 0 and anc == "middle"
            ],
            key=lambda item: (item[1], item[3]),
        )
        self.assertTrue(ruler_num_texts)
        for _x, y, fsz, pos_num in ruler_num_texts:
            line_idx = (pos_num - 1) // 50
            ruler_y = horiz_ys[line_idx]
            self.assertLess(y + fsz * 0.2, ruler_y - 2.0)

        # Verify adjacent single-character sequence cells have non-overlapping horizontal centers
        single_chars = [
            (x, y, fsz)
            for x, y, txt, fsz, _col, anc, _b in scene.texts
            if len(txt) == 1 and txt in "ACGTUN" and anc == "middle"
        ]
        row_0 = sorted([item for item in single_chars if abs(item[1] - single_chars[0][1]) < 2.0], key=lambda it: it[0])
        self.assertGreater(len(row_0), 1)
        dx = row_0[1][0] - row_0[0][0]
        self.assertGreater(dx, row_0[0][2] * 0.8)

        svg = render_annotated_sequence_svg(rec, options=opts, page=PageSetup())
        self.assertIn("<svg ", svg)


if __name__ == "__main__":
    unittest.main()
