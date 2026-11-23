"""Unit and GUI integration tests for Phase 2: Plasmid & Feature Schematics."""

from __future__ import annotations

import unittest

from pybioedit.models import (
    SequenceAnnotation,
    SequenceRecord,
    build_circular_map_layout,
    build_linear_map_layout,
    filter_restriction_sites,
)
from pybioedit.ui.plasmid_map_window import render_plasmid_map_svg


class TestPhase2PlasmidMap(unittest.TestCase):
    def _sample_plasmid(self) -> SequenceRecord:
        seq = (
            "GAATTC" + "A" * 24 +
            "GGATCC" + "C" * 24 +
            "GGATCC" + "G" * 24 +
            "TCTAGA" + "T" * 24
        )
        anns = [
            SequenceAnnotation(label="Promoter", start=5, end=25, category="Promoter", strand="+", color="#2e7d32"),
            SequenceAnnotation(label="GFP_CDS", start=20, end=75, category="CDS", strand="+", color="#1565c0"),
            SequenceAnnotation(label="AmpR", start=80, end=115, category="CDS", strand="-", color="#c62828"),
        ]
        return SequenceRecord.from_str(
            name="pTestVector",
            seq_str=seq,
            annotations=anns,
            topology="circular",
            methylation={"Dam"},
        )

    def test_restriction_site_filtering_modes(self) -> None:
        rec = self._sample_plasmid()
        unique_sites = filter_restriction_sites(rec, cutter_mode="unique")
        unique_names = {s.enzyme for s in unique_sites}
        self.assertIn("EcoRI", unique_names)
        self.assertNotIn("BamHI", unique_names)
        self.assertNotIn("XbaI", unique_names)

        all_with_blocked = filter_restriction_sites(
            rec, cutter_mode="all", include_methylation_blocked=True
        )
        self.assertIn("XbaI", {s.enzyme for s in all_with_blocked})

        dual_sites = filter_restriction_sites(rec, cutter_mode="dual")
        self.assertEqual({s.enzyme for s in dual_sites}, {"BamHI"})

    def test_circular_and_linear_layout_lane_stacking(self) -> None:
        rec = self._sample_plasmid()
        sites = filter_restriction_sites(rec, cutter_mode="unique")

        circ = build_circular_map_layout(rec, width=800, height=600, sites=sites)
        self.assertEqual(circ.seq_length, 120)
        self.assertEqual(len(circ.features), 3)
        prom = next(f for f in circ.features if f.label == "Promoter")
        gfp = next(f for f in circ.features if f.label == "GFP_CDS")
        self.assertNotEqual(prom.lane, gfp.lane)

        lin = build_linear_map_layout(rec, width=900, height=450, sites=sites)
        self.assertEqual(lin.seq_length, 120)
        self.assertEqual(len(lin.features), 3)
        lin_prom = next(f for f in lin.features if f.label == "Promoter")
        lin_gfp = next(f for f in lin.features if f.label == "GFP_CDS")
        self.assertNotEqual(lin_prom.lane, lin_gfp.lane)

    def test_render_plasmid_map_svg_circular_and_linear(self) -> None:
        rec = self._sample_plasmid()
        svg_circ = render_plasmid_map_svg(rec, map_mode="circular", cutter_mode="unique")
        self.assertTrue(svg_circ.startswith("<svg "))
        self.assertIn("pTestVector", svg_circ)
        self.assertIn("GFP_CDS", svg_circ)
        self.assertIn("EcoRI", svg_circ)
        self.assertIn("<circle ", svg_circ)

        svg_lin = render_plasmid_map_svg(rec, map_mode="linear", cutter_mode="unique")
        self.assertTrue(svg_lin.startswith("<svg "))
        self.assertIn("pTestVector (120 bp, circular)", svg_lin)
        self.assertIn("AmpR", svg_lin)

    def test_plasmid_map_gui_window_and_jump_wiring(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.ui.main_window import PyBioEditSession
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")

        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        try:
            rec = self._sample_plasmid()
            session = PyBioEditSession(root=root)
            win = session.new_window(records=[rec], load_demo=False)
            win.update_idletasks()

            map_win = win.open_plasmid_map(0)
            self.assertIsNotNone(map_win)
            map_win.update_idletasks()
            self.assertEqual(map_win.map_mode_var.get(), "circular")

            map_win.map_mode_var.set("linear")
            map_win.redraw()
            map_win.update_idletasks()

            # Trigger jump callback to open SequenceEditorWindow at bp 31 (BamHI site)
            self.assertIsNotNone(map_win.on_jump_to_position)
            map_win.on_jump_to_position(31)
            map_win.destroy()
            win.destroy()
        finally:
            root.destroy()


if __name__ == "__main__":
    unittest.main()
