"""Unit tests for Patch 2: Multiple Alignment Graphics Export."""

from __future__ import annotations

import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from pybioedit.config.keybindings import ACTION_GROUPS, ACTION_LABELS
from pybioedit.io.alignment_export import (
    AlignmentGraphicOptions,
    compute_line_ungapped_bounds,
    export_alignment_graphic_svg,
    render_alignment_graphic_svg_pages,
)
from pybioedit.io.sequence_export import PageSetup
from pybioedit.models import SequenceRecord


class TestPatch2AlignmentExport(unittest.TestCase):
    def test_compute_line_ungapped_bounds_with_gaps(self) -> None:
        seq = "--ACG--T--"
        self.assertEqual(compute_line_ungapped_bounds(seq, 0, 5), (1, 3))
        self.assertEqual(compute_line_ungapped_bounds(seq, 5, 10), (4, 4))
        self.assertEqual(compute_line_ungapped_bounds("-----", 0, 5), (None, None))

    def test_render_svg_blocks_of_ten_ruler_positions_and_shading_modes(self) -> None:
        recs = [
            SequenceRecord.from_str("SeqA", "ACGTACGTACGTACGTACGTACGT"),  # 24 cols
            SequenceRecord.from_str("SeqB", "ACGT--GTACGTACGTACGTACGT"),
            SequenceRecord.from_str("SeqC", "ACGTACGTACGTACGTACGTACGA"),
        ]
        for mode in ("Color", "Identity", "Conservation", "Dots"):
            opts = AlignmentGraphicOptions(
                seq_type="DNA",
                shade_mode=mode,
                block_size=10,
                blocks_per_line=2,  # 20 cols per line -> 2 wrapped blocks
                show_ruler=True,
                show_seq_positions=True,
                show_consensus=True,
                title=f"Test {mode}",
            )
            pages = render_alignment_graphic_svg_pages(recs, options=opts, page=PageSetup("US Letter", "landscape"))
            self.assertGreaterEqual(len(pages), 1)
            root = ET.fromstring(pages[0])
            self.assertTrue(root.tag.endswith("svg"))
            # Ruler labels 1, 11, 21 must appear
            texts = [el.text for el in root.iter() if el.text]
            self.assertIn("1", texts)
            self.assertIn("11", texts)
            self.assertIn("21", texts)
            # Dots mode must mask matching residues with "."
            if mode == "Dots":
                self.assertIn(".", texts)

    def test_multipage_export_writes_valid_svg_files(self) -> None:
        recs = [SequenceRecord.from_str(f"S{i}", "ACGT" * 40) for i in range(18)]
        opts = AlignmentGraphicOptions(blocks_per_line=2, font_size=10.0)
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "aln_fig.svg"
            written = export_alignment_graphic_svg(out, recs, options=opts, page=PageSetup("US Letter", "portrait"))
            self.assertGreater(len(written), 1)
            for p in written:
                self.assertTrue(p.is_file())
                ET.fromstring(p.read_text(encoding="utf-8"))

    def test_keybinding_and_action_group_registered(self) -> None:
        self.assertIn("file.export_alignment_graphic", ACTION_LABELS)
        grouped = {aid for _g, ids in ACTION_GROUPS for aid in ids}
        self.assertIn("file.export_alignment_graphic", grouped)


if __name__ == "__main__":
    unittest.main()
