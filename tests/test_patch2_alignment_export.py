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


    def test_conservation_shading_uses_variable_color_scheme_not_uniform(self) -> None:
        recs = [
            SequenceRecord.from_str("P1", "ACDEFGHIKLMNPQRSTVWY"),
            SequenceRecord.from_str("P2", "ACDEFGHIKLMNPQRSTVWY"),
            SequenceRecord.from_str("P3", "ACDEFGHIKLMNPQRSTVWY"),
        ]
        opts = AlignmentGraphicOptions(
            seq_type="AA",
            shade_mode="Conservation",
            consensus_threshold=0.50,
            blocks_per_line=None,
        )
        pages = render_alignment_graphic_svg_pages(recs, options=opts, page=PageSetup("US Letter", "landscape"))
        root = ET.fromstring(pages[0])
        fills = {el.attrib.get("fill", "").lower() for el in root.iter() if el.tag.endswith("rect")}
        fills.discard("#ffffff")
        # Variable residue colors from ClustalX/Chemical scheme (not a single uniform shade)
        self.assertGreaterEqual(len(fills), 4, f"Expected variable conservation colors, got {fills}")

    def test_dynamic_blocks_per_line_scales_with_font_size(self) -> None:
        recs = [SequenceRecord.from_str("S1", "ACGT" * 30)]  # 120 cols
        small_svg = render_alignment_graphic_svg_pages(
            recs,
            options=AlignmentGraphicOptions(font_size=7.0, blocks_per_line=None),
            page=PageSetup("US Letter", "landscape"),
        )[0]
        large_svg = render_alignment_graphic_svg_pages(
            recs,
            options=AlignmentGraphicOptions(font_size=14.0, blocks_per_line=None),
            page=PageSetup("US Letter", "landscape"),
        )[0]
        # Smaller font fits more 10-bp blocks per line -> fewer wrapped ruler lines
        self.assertGreater(large_svg.count("Consensus"), small_svg.count("Consensus"))

    def test_main_window_passes_selected_indices_to_alignment_export(self) -> None:
        mw_src = (Path(__file__).resolve().parents[1] / "src/pybioedit/ui_qt/main_window.py").read_text(encoding="utf-8")
        self.assertIn("selected_indices=self._target_rows()", mw_src)

if __name__ == "__main__":
    unittest.main()
