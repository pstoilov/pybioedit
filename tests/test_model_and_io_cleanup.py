"""Unit tests for SequenceAnnotation score/source_track fields and shared GenBank metadata resolver."""

from __future__ import annotations

import unittest

from pybioedit.io.alignment_io import resolve_genbank_feature_metadata
from pybioedit.models import SequenceAnnotation
from pybioedit.tools.base import ToolJobSpec
from pybioedit.tools.remote.ucsc_api import UcscGenomeBrowserTool


class TestModelAndIoCleanup(unittest.TestCase):
    def test_sequence_annotation_score_and_source_track_clone(self) -> None:
        ann = SequenceAnnotation(
            label="Peak_1",
            name="Peak_1",
            start=10,
            end=50,
            category="encodePeaks",
            score=875.5,
            source_track="encodePeaks",
        )
        self.assertEqual(ann.score, 875.5)
        self.assertEqual(ann.source_track, "encodePeaks")

        cloned = ann.clone()
        self.assertEqual(cloned.score, 875.5)
        self.assertEqual(cloned.source_track, "encodePeaks")

    def test_resolve_genbank_feature_metadata_priority_and_colors(self) -> None:
        name, label, cat, color, used_pal = resolve_genbank_feature_metadata(
            "Region",
            {
                "region_name": ["DNA-binding domain"],
                "gene": ["TP53"],
                "ApEinfo_fwdcolor": ["#00AAFF"],
            },
            color_idx=0,
        )
        self.assertEqual(name, "DNA-binding domain")
        self.assertEqual(label, "DNA-binding ")
        self.assertEqual(color, "#00aaff")
        self.assertFalse(used_pal)

        # Fallback to gene and palette when no region_name or explicit color is present
        name2, label2, cat2, color2, used_pal2 = resolve_genbank_feature_metadata(
            "CDS",
            {"gene": ["BRCA1"], "label": ["BRCA1_CDS"]},
            color_idx=2,
        )
        self.assertEqual(name2, "BRCA1")
        self.assertEqual(label2, "BRCA1_CDS")
        self.assertEqual(cat2, "CDS")
        self.assertTrue(color2.startswith("#"))
        self.assertTrue(used_pal2)

    def test_ucsc_annotations_populate_score_and_source_track(self) -> None:
        def mock_fetcher(url: str, _timeout: float) -> dict:
            if "/list/tracks?" in url:
                return {"hg38": {"encodePeaks": {"shortLabel": "ENCODE", "type": "narrowPeak"}}}
            if "/getData/sequence?" in url:
                return {"dna": "ACGT" * 25}
            if "track=encodePeaks" in url:
                return {
                    "encodePeaks": [
                        {"name": "Peak_1", "chromStart": 110, "chromEnd": 130, "signalValue": 12.5}
                    ]
                }
            return {}

        tool = UcscGenomeBrowserTool(fetcher=mock_fetcher)
        res = tool.run(
            ToolJobSpec(
                tool_id="ucsc_api",
                records=[],
                params={
                    "genome": "hg38",
                    "region": "chr11:100-200",
                    "is_zero_based": True,
                    "tracks": ["encodePeaks"],
                },
            )
        )
        self.assertTrue(res.success)
        ann = res.new_records[0].annotations[0]
        self.assertEqual(ann.score, 12.5)
        self.assertEqual(ann.source_track, "encodePeaks")


if __name__ == "__main__":
    unittest.main()
