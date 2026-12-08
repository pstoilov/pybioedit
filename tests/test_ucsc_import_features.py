"""Unit and Qt tests for UCSC track grouping, scores, color schemes, filtering, and exclusion."""

from __future__ import annotations

import ast
import importlib.util
import unittest
from pathlib import Path

from pybioedit.tools.base import ToolJobSpec
from pybioedit.tools.remote.ucsc_api import (
    UcscGenomeBrowserTool,
    UcscTrackInfo,
    extract_ucsc_item_score,
    filter_ucsc_records_by_annotations,
    is_excluded_ucsc_track,
    parse_ucsc_rgb_color,
    shade_color_by_score,
)


class TestUcscImportFeatures(unittest.TestCase):
    def _mock_ucsc_result(self, include_continuous: bool = False):
        def mock_fetcher(url: str, _timeout: float) -> dict:
            if "/list/tracks?" in url:
                return {
                    "hg38": {
                        "ncbiRefSeq": {
                            "shortLabel": "NCBI RefSeq",
                            "group": "genes",
                            "type": "genePred",
                            "color": "12,12,120",
                        },
                        "encodePeaks": {
                            "shortLabel": "ENCODE Peaks",
                            "group": "regulation",
                            "type": "narrowPeak",
                            "color": "200,0,0",
                            "spectrum": "on",
                        },
                        "phyloP100way": {
                            "shortLabel": "PhyloP 100way",
                            "group": "compGeno",
                            "type": "bigWig -20 10",
                        },
                        "customSignal": {
                            "shortLabel": "Custom Signal",
                            "group": "regulation",
                            "type": "bigWig 0 100",
                        },
                    }
                }
            if "/getData/sequence?" in url:
                return {"dna": "ACGT" * 25}
            if "track=ncbiRefSeq" in url:
                return {
                    "ncbiRefSeq": [
                        {
                            "name2": "GENE_A",
                            "txStart": 100,
                            "txEnd": 140,
                            "strand": "+",
                            "score": 850,
                        },
                        {
                            "name2": "GENE_B",
                            "txStart": 150,
                            "txEnd": 190,
                            "strand": "-",
                            "score": 420,
                            "itemRgb": "0,180,90",
                        },
                    ]
                }
            if "track=encodePeaks" in url:
                return {
                    "encodePeaks": [
                        {
                            "name": "Peak_1",
                            "chromStart": 110,
                            "chromEnd": 130,
                            "signalValue": 12.75,
                        },
                        {
                            "name": "Peak_2",
                            "chromStart": 160,
                            "chromEnd": 180,
                            "value": 4.5,
                        },
                    ]
                }
            if "track=phyloP100way" in url or "track=customSignal" in url:
                raise AssertionError(f"Continuous track should not be fetched: {url}")
            return {}

        tracks = ["ncbiRefSeq", "encodePeaks"]
        if include_continuous:
            tracks.extend(["phyloP100way", "customSignal", "multiz100way"])

        tool = UcscGenomeBrowserTool(fetcher=mock_fetcher)
        spec = ToolJobSpec(
            tool_id="ucsc_api",
            records=[],
            params={
                "genome": "hg38",
                "region": "chr11:100-200",
                "is_zero_based": True,
                "tracks": tracks,
            },
        )
        return tool.run(spec)

    def test_extract_ucsc_item_score_priority(self) -> None:
        self.assertEqual(extract_ucsc_item_score({"score": 900}), "900")
        self.assertEqual(extract_ucsc_item_score({"value": 3.25}), "3.25")
        self.assertEqual(extract_ucsc_item_score({"signalValue": 14.0}), "14")
        self.assertEqual(extract_ucsc_item_score({"pValue": 2.5}), "2.5")
        self.assertEqual(extract_ucsc_item_score({"name": "no_score"}), "")

    def test_rgb_and_score_shading_helpers(self) -> None:
        self.assertEqual(parse_ucsc_rgb_color("255,0,128"), "#ff0080")
        self.assertIsNone(parse_ucsc_rgb_color("0,0,0", ignore_black=True))
        self.assertEqual(parse_ucsc_rgb_color("0,0,0", ignore_black=False), "#000000")
        self.assertIsNone(parse_ucsc_rgb_color("bad"))

        low_c = shade_color_by_score("#0000ff", 100.0, 0.0, 1000.0)
        high_c = shade_color_by_score("#0000ff", 1000.0, 0.0, 1000.0)
        self.assertEqual(high_c, "#0000ff")
        # Lower score produces a lighter tint (higher red/green channels)
        self.assertGreater(int(low_c[1:3], 16), int(high_c[1:3], 16))

    def test_excluded_continuous_and_alignment_tracks(self) -> None:
        self.assertTrue(is_excluded_ucsc_track("phastCons100way"))
        self.assertTrue(is_excluded_ucsc_track("phyloP100way"))
        self.assertTrue(is_excluded_ucsc_track("multiz100way"))
        self.assertTrue(is_excluded_ucsc_track("gc5BaseBw"))
        self.assertTrue(
            is_excluded_ucsc_track(
                "myCustomTrack",
                UcscTrackInfo("myCustomTrack", "Signal", track_type="bigWig 0 10"),
            )
        )
        self.assertFalse(
            is_excluded_ucsc_track(
                "ncbiRefSeq",
                UcscTrackInfo("ncbiRefSeq", "RefSeq", track_type="genePred"),
            )
        )

        res = self._mock_ucsc_result(include_continuous=True)
        self.assertTrue(res.success)
        self.assertEqual(
            res.metadata["skipped_tracks"],
            ["phyloP100way", "customSignal", "multiz100way"],
        )
        self.assertIn("Skipped 3 continuous/alignment track(s)", res.summary)

    def test_item_rgb_override_score_shading_and_uniform_track_colors(self) -> None:
        res = self._mock_ucsc_result()
        self.assertTrue(res.success)
        self.assertIn("Track", res.columns)
        self.assertIn("Score", res.columns)

        rec = res.new_records[0]
        self.assertEqual(len(rec.annotations), 4)

        # Priority 1: GENE_B has itemRgb="0,180,90" -> overrides score shading & track color
        self.assertEqual(rec.annotations[1].color, "#00b45a")

        # Priority 2: GENE_A (score 850, no itemRgb) uses trackDb color (12,12,120) shaded by 850/1000
        expected_gene_a = shade_color_by_score("#0c0c78", 850.0, 0.0, 1000.0)
        self.assertEqual(rec.annotations[0].color, expected_gene_a)

        # Peak_1 (12.75) vs Peak_2 (4.5) in encodePeaks -> Peak_1 is full base red (#c80000), Peak_2 is lighter tint
        self.assertEqual(rec.annotations[2].color, "#c80000")
        self.assertNotEqual(rec.annotations[2].color, rec.annotations[3].color)
        self.assertGreater(int(rec.annotations[3].color[3:5], 16), int(rec.annotations[2].color[3:5], 16))

        # Scores extracted into notes and track group metadata with score_min/score_max
        self.assertIn("Score: 850", rec.annotations[0].notes)
        self.assertIn("Score: 12.75", rec.annotations[2].notes)
        self.assertIn("Score: 4.5", rec.annotations[3].notes)

        groups = res.metadata.get("ucsc_tracks")
        self.assertEqual(len(groups), 2)
        self.assertEqual(groups[0]["track"], "ncbiRefSeq")
        self.assertEqual(groups[0]["score_min"], 420.0)
        self.assertEqual(groups[0]["score_max"], 850.0)
        # Uniform colors are identical within each track and distinct across tracks
        self.assertEqual(
            groups[0]["items"][0]["uniform_color"],
            groups[0]["items"][1]["uniform_color"],
        )
        self.assertNotEqual(
            groups[0]["items"][0]["uniform_color"],
            groups[1]["items"][0]["uniform_color"],
        )

    def test_filter_ucsc_records_by_selected_annotations_and_color_overrides(self) -> None:
        res = self._mock_ucsc_result()
        filtered = filter_ucsc_records_by_annotations(
            res.new_records,
            {1, 3},
            color_overrides={1: "#112233", 3: "#445566"},
        )
        self.assertEqual(len(filtered), 1)
        self.assertEqual([a.name for a in filtered[0].annotations], ["GENE_B", "Peak_2"])
        self.assertEqual([a.color for a in filtered[0].annotations], ["#112233", "#445566"])
        # Original record remains unmodified
        self.assertEqual(len(res.new_records[0].annotations), 4)
        self.assertEqual(res.new_records[0].annotations[1].color, "#00b45a")

        empty_filtered = filter_ucsc_records_by_annotations(res.new_records, set())
        self.assertEqual(empty_filtered[0].annotations, [])

    def test_qt_tool_dialog_and_extension_wire_filters_and_exclusions(self) -> None:
        repo_root = Path(__file__).resolve().parents[1]
        td_path = repo_root / "src" / "pybioedit" / "ui_qt" / "tool_dialogs.py"
        src = td_path.read_text(encoding="utf-8")
        ast.parse(src, filename=str(td_path))
        self.assertIn("ucsc_color_mode_combo", src)
        self.assertIn("reset_ucsc_score_filters", src)
        self.assertIn("_apply_ucsc_track_score_filter", src)
        self.assertIn("_ucsc_color_overrides_for_mode", src)

        ucsc_js = (repo_root / "browser-extension" / "translators" / "ucsc.js").read_text(encoding="utf-8")
        self.assertIn("phastCons", ucsc_js)
        self.assertIn("phyloP", ucsc_js)
        self.assertIn("multiz", ucsc_js)

    def test_live_qt_ucsc_tree_selection_score_filter_and_colors_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")

        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QApplication
        from pybioedit.config.preferences import UserPreferences
        from pybioedit.ui_qt.tool_dialogs import QtToolJobRunnerDialog

        app = QApplication.instance() or QApplication([])
        res = self._mock_ucsc_result()

        class _DummyPlugin:
            tool_id = "ucsc_api"
            display_name = "UCSC Genome Browser API"

            def run(self, *_a, **_kw):
                return res

        dlg = QtToolJobRunnerDialog(
            plugin=_DummyPlugin(),  # type: ignore[arg-type]
            spec=ToolJobSpec(tool_id="ucsc_api", records=[]),
            preferences=UserPreferences(),
        )
        dlg._worker.wait(5000)
        app.processEvents()

        # All 4 features selected initially
        self.assertEqual(dlg.selected_ucsc_annotation_indices(), {0, 1, 2, 3})

        # Inline per-track score filter: set ncbiRefSeq Min=600 -> unchecks GENE_B (420), keeps GENE_A (850)
        _, min_spin, _max_spin, _, _ = dlg._ucsc_score_filters["ncbiRefSeq"]
        min_spin.setValue(600.0)
        self.assertEqual(dlg.selected_ucsc_annotation_indices(), {0, 2, 3})

        # Reset score filters -> restores all 4
        dlg.reset_ucsc_score_filters()
        self.assertEqual(dlg.selected_ucsc_annotation_indices(), {0, 1, 2, 3})

        # Switch to Uniform Track Color mode -> GENE_A and GENE_B get identical uniform track color
        dlg.ucsc_color_mode_combo.setCurrentIndex(1)
        uniform_recs = dlg._build_records_for_import(res)
        self.assertEqual(uniform_recs[0].annotations[0].color, uniform_recs[0].annotations[1].color)

        # Switch back to UCSC / Score-Shaded mode -> GENE_B restores itemRgb (#00b45a)
        dlg.ucsc_color_mode_combo.setCurrentIndex(0)
        ucsc_recs = dlg._build_records_for_import(res)
        self.assertEqual(ucsc_recs[0].annotations[1].color, "#00b45a")

        # Uncheck entire first track -> only second track's features remain
        dlg.ucsc_tree.topLevelItem(0).setCheckState(0, Qt.CheckState.Unchecked)
        self.assertEqual(dlg.selected_ucsc_annotation_indices(), {2, 3})

        # Deselect all -> 0 annotations
        dlg.deselect_all_ucsc_features()
        self.assertEqual(dlg.selected_ucsc_annotation_indices(), set())

        # Select all -> all 4 restored
        dlg.select_all_ucsc_features()
        self.assertEqual(dlg.selected_ucsc_annotation_indices(), {0, 1, 2, 3})
        dlg.close()


if __name__ == "__main__":
    unittest.main()
