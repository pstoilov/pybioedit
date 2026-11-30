"""Tests for v102 reusable gel electrophoresis simulator, custom ladders, and restriction digest."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import tempfile
import unittest

from pybioedit.io import render_gel_svg
from pybioedit.models import (
    BUILTIN_LADDERS,
    GelLadder,
    GelSimulationConfig,
    SequenceRecord,
    build_digest_gel_lanes,
    build_ladder_lane,
    compute_probe_overlap_span,
    digest_sequence_with_fragments,
    load_custom_ladders,
    save_custom_ladders,
    band_diffusion_scale,
    band_resolution_status,
    gel_resolution_limits,
    simulate_mobility,
)


class TestGelAndDigestV102(unittest.TestCase):
    def test_agarose_mobility_monotonic_with_size_and_concentration(self) -> None:
        y_10k = simulate_mobility(10000, 1.0)
        y_3k = simulate_mobility(3000, 1.0)
        y_500 = simulate_mobility(500, 1.0)
        self.assertLess(y_10k, y_3k)
        self.assertLess(y_3k, y_500)
        self.assertGreater(simulate_mobility(1000, 0.7), simulate_mobility(1000, 2.0))

    def test_per_lane_intensity_scaling_for_stain_and_end_label(self) -> None:
        seq1 = ("A" * 95) + "GAATTC" + ("C" * 294) + "GGATCC" + ("T" * 5)
        rec1 = SequenceRecord.from_str("PlasmidA", seq1, topology="circular")
        seq2 = ("A" * 49) + "GAATTC" + ("T" * 45)
        rec2 = SequenceRecord.from_str("LinearB", seq2, topology="linear")

        d1 = digest_sequence_with_fragments(rec1, ["EcoRI", "BamHI"])
        d2 = digest_sequence_with_fragments(rec2, ["EcoRI", "BamHI"])

        lanes_stain, skipped = build_digest_gel_lanes([d1, d2], detection_method="stain")
        self.assertEqual(skipped, [])
        self.assertEqual(len(lanes_stain), 2)
        self.assertAlmostEqual(max(b.intensity for b in lanes_stain[0].bands), 1.0)
        self.assertAlmostEqual(max(b.intensity for b in lanes_stain[1].bands), 1.0)
        self.assertLess(min(b.intensity for b in lanes_stain[0].bands), 0.5)

        lanes_end, _ = build_digest_gel_lanes([d1, d2], detection_method="end_label")
        self.assertTrue(all(abs(b.intensity - 1.0) < 1e-6 for b in lanes_end[0].bands))

    def test_uncut_circular_omitted_from_gel_lanes_and_reported(self) -> None:
        circ = SequenceRecord.from_str("UncutPlasmid", "A" * 500, topology="circular")
        lin = SequenceRecord.from_str("UncutLinear", "C" * 500, topology="linear")
        dc = digest_sequence_with_fragments(circ, ["EcoRI"])
        dl = digest_sequence_with_fragments(lin, ["EcoRI"])

        self.assertTrue(dc.is_uncut_circular)
        self.assertFalse(dl.is_uncut_circular)

        lanes, skipped = build_digest_gel_lanes([dc, dl], detection_method="stain")
        self.assertEqual(skipped, ["UncutPlasmid"])
        self.assertEqual([ln.name for ln in lanes], ["UncutLinear"])

    def test_southern_blot_probe_furthest_span_and_revcomp(self) -> None:
        probe = "ATGCGATCGATCGATCGATC" + "TTTTTTTTTT" + "GCTAGCTAGCTAGCTAGCTA"  # 50 bp
        frag_full = "AAA" + "ATGCGATCGATCGATCGATC" + "CCCCCCCCCC" + "GCTAGCTAGCTAGCTAGCTA" + "GGG"
        self.assertEqual(compute_probe_overlap_span(frag_full, probe, min_seed=10), 50)

        frag_part = "AAA" + "ATGCGATCGATCGATCGATC" + "GGGGGGGGGGGGGGGGGGGG"
        self.assertEqual(compute_probe_overlap_span(frag_part, probe, min_seed=10), 20)

        self.assertEqual(compute_probe_overlap_span("CCCCCCCCCCCCCCCCCCCCCCCCCC", probe, min_seed=10), 0)

        seq = frag_full + "GAATTC" + frag_part + "GAATTC" + ("C" * 40)
        rec = SequenceRecord.from_str("SouthernSeq", seq, topology="linear")
        dres = digest_sequence_with_fragments(rec, ["EcoRI"])
        lanes, _ = build_digest_gel_lanes([dres], detection_method="southern_blot", probe_seq=probe)
        self.assertEqual(len(lanes), 1)
        self.assertEqual(len(lanes[0].bands), 2)
        intensities = sorted(b.intensity for b in lanes[0].bands)
        self.assertAlmostEqual(intensities[1], 1.0, places=3)
        self.assertAlmostEqual(intensities[0], 20.0 / 50.0, places=3)

    def test_custom_ladders_roundtrip_and_svg_export(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "ladders.json"
            custom = {
                "Lab Marker": GelLadder(
                    name="Lab Marker",
                    sizes=(4000, 2000, 1000, 500),
                    reference_sizes=(2000,),
                    unit="bp",
                    builtin=False,
                )
            }
            save_custom_ladders(custom, path=p)
            loaded = load_custom_ladders(path=p)
            self.assertIn("Lab Marker", loaded)
            self.assertEqual(loaded["Lab Marker"].sizes, (4000, 2000, 1000, 500))

            svg = render_gel_svg(
                [build_ladder_lane(BUILTIN_LADDERS["NEB 1 kb Plus"])],
                config=GelSimulationConfig(concentration_pct=1.2, dark_uv_style=True),
                title="Test Gel",
            )
            self.assertIn("<svg ", svg)
            self.assertIn("Test Gel", svg)
            self.assertIn("3 kb", svg)

    def test_live_qt_digest_window_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.digest_window import QtRestrictionDigestWindow

        app = QApplication.instance() or QApplication([])
        r1 = SequenceRecord.from_str("pCirc", ("A" * 200) + "GAATTC" + ("C" * 300), topology="circular")
        r2 = SequenceRecord.from_str("pUncut", "G" * 400, topology="circular")
        win = QtRestrictionDigestWindow([r1, r2], initial_selected_indices=[0, 1])
        win.selected_enzymes = {"EcoRI"}
        win.recompute_digest()
        self.assertFalse(win.uncut_notice_lbl.isHidden())
        self.assertIn("pUncut", win.uncut_notice_lbl.text())
        self.assertEqual(len(win.gel_canvas.lanes), 2)
        win.close()
        self.assertIsNotNone(app)


    def test_reptation_floor_runoff_and_diffusion_scaling(self) -> None:
        lo_1, hi_1 = gel_resolution_limits(1.0)
        lo_2, hi_2 = gel_resolution_limits(2.0)
        self.assertGreater(lo_1, lo_2)
        self.assertGreater(hi_1, hi_2)

        # Reptation zone above upper limit: bands compress near the non-zero reptation floor
        self.assertEqual(band_resolution_status(30000, 1.0), "reptation")
        y_20k = simulate_mobility(20000, 1.0)
        y_40k = simulate_mobility(40000, 1.0)
        self.assertGreater(y_40k, 0.05)
        self.assertLess(abs(y_20k - y_40k), 0.03)

        # Run-off below lower limit: mobility exceeds 1.0
        self.assertEqual(band_resolution_status(25, 1.0), "run_off")
        self.assertGreater(simulate_mobility(25, 1.0), 1.0)

        # Diffusion broadening increases for small fragments < 300 bp
        self.assertEqual(band_diffusion_scale(1000), 1.0)
        self.assertGreater(band_diffusion_scale(100), 1.2)
        self.assertGreater(band_diffusion_scale(50), band_diffusion_scale(100))

if __name__ == "__main__":
    unittest.main()
