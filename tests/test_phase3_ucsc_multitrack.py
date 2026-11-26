"""Unit tests for Step 1: UCSC single-field region parser, 0/1-based coords, multi-track fetch, and track discovery."""

from __future__ import annotations

import unittest

from pybioedit.tools import (
    ToolJobSpec,
    UcscGenomeBrowserTool,
    fetch_ucsc_genome_tracks,
    parse_ucsc_region,
    parse_ucsc_tracks_payload,
)


class TestUcscMultiTrackStep1(unittest.TestCase):
    def test_parse_ucsc_region_one_based_and_zero_based(self) -> None:
        self.assertEqual(
            parse_ucsc_region("chr17:7,668,402-7,687,550", is_zero_based=False),
            ("chr17", 7668402, 7687550),
        )
        self.assertEqual(
            parse_ucsc_region(" chr11 : 100 - 200 ", is_zero_based=True),
            ("chr11", 101, 200),
        )
        with self.assertRaises(ValueError):
            parse_ucsc_region("chr11:0-100", is_zero_based=False)
        with self.assertRaises(ValueError):
            parse_ucsc_region("chr11:100-100", is_zero_based=True)
        with self.assertRaises(ValueError):
            parse_ucsc_region("bad_region")

    def test_multi_track_fetch_and_zero_based_api_coordinates(self) -> None:
        seen_urls: list[str] = []

        def mock_fetcher(url: str, _timeout: float) -> dict:
            seen_urls.append(url)
            if "/getData/sequence?" in url:
                return {"dna": "ACGT" * 25}
            if "track=ncbiRefSeq" in url:
                return {
                    "ncbiRefSeq": [
                        {
                            "name2": "GENE1",
                            "txStart": 100,
                            "txEnd": 150,
                            "strand": "+",
                            "exonStarts": "100,130,",
                            "exonEnds": "120,150,",
                        }
                    ]
                }
            if "track=cpgIslandExt" in url:
                return {
                    "cpgIslandExt": [
                        {
                            "name": "CpG_1",
                            "chromStart": 110,
                            "chromEnd": 140,
                        }
                    ]
                }
            return {}

        tool = UcscGenomeBrowserTool(fetcher=mock_fetcher)
        spec = ToolJobSpec(
            tool_id="ucsc_api",
            records=[],
            params={
                "genome": "hg38",
                "region": "chr11:100-200",
                "is_zero_based": True,
                "tracks": ["ncbiRefSeq", "cpgIslandExt", "ncbiRefSeq"],
            },
        )
        res = tool.run(spec)
        self.assertTrue(res.success)
        self.assertEqual(len(res.new_records), 1)
        rec = res.new_records[0]
        self.assertEqual(rec.name, "hg38_chr11_101_200")
        self.assertEqual(len(rec.annotations), 2)
        self.assertTrue(any("start=100&end=200" in u for u in seen_urls))
        self.assertEqual(sum(1 for u in seen_urls if "/getData/track?" in u), 2)
        notes = [a.notes for a in rec.annotations]
        self.assertTrue(any("ncbiRefSeq" in n for n in notes))
        self.assertTrue(any("cpgIslandExt" in n for n in notes))

    def test_fetch_and_parse_ucsc_genome_tracks(self) -> None:
        sample_payload = {
            "downloadTime": "2026:11:26",
            "hg38": {
                "ncbiRefSeq": {
                    "shortLabel": "NCBI RefSeq",
                    "longLabel": "NCBI RefSeq genes",
                    "group": "genes",
                    "type": "genePred",
                },
                "encodeReg": {
                    "compositeTrack": "on",
                    "shortLabel": "ENCODE Regulation",
                    "group": "regulation",
                    "cpgIslandExt": {
                        "shortLabel": "CpG Islands",
                        "longLabel": "CpG Islands (Islands < 300 bases are light green)",
                        "type": "bed 4",
                    },
                },
            },
        }
        tracks = fetch_ucsc_genome_tracks(
            "hg38",
            fetcher=lambda _u, _t: sample_payload,
            use_cache=False,
        )
        ids = {t.track_id for t in tracks}
        self.assertEqual(ids, {"ncbiRefSeq", "cpgIslandExt"})
        cpg = [t for t in tracks if t.track_id == "cpgIslandExt"][0]
        self.assertEqual(cpg.group, "regulation")
        self.assertEqual(cpg.short_label, "CpG Islands")


if __name__ == "__main__":
    unittest.main()
