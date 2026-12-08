"""Unit tests for Ensembl & UniProt remote importers and polished extension manifest."""

from __future__ import annotations

import json
import unittest
from pathlib import Path

from pybioedit.connector_imports import build_import_job_spec
from pybioedit.tools.remote.ensembl import EnsemblImportTool, parse_ensembl_region
from pybioedit.tools.remote.uniprot import UniProtImportTool, parse_uniprot_entry_json


class TestConnectorEnsemblAndUniProt(unittest.TestCase):
    def test_ensembl_gene_id_import_with_exons(self) -> None:
        envelope = {
            "source": "ensembl",
            "page_url": "https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000141510",
            "action": "open_new",
            "payload": {
                "ensembl_id": "ENSG00000141510",
                "species": "Homo_sapiens",
                "seq_type": "genomic",
                "rest_base": "https://rest.ensembl.org",
            },
        }
        tool_id, spec, label = build_import_job_spec(envelope)
        self.assertEqual(tool_id, "ensembl")
        self.assertIn("ENSG00000141510", label)

        def mock_req(url: str, _timeout: float):
            if "/lookup/id/ENSG00000141510" in url:
                return {
                    "id": "ENSG00000141510",
                    "display_name": "TP53",
                    "species": "homo_sapiens",
                    "description": "tumor protein p53",
                    "start": 1001,
                    "end": 1040,
                    "strand": 1,
                    "Transcript": [
                        {
                            "id": "ENST00000269305",
                            "display_name": "TP53-201",
                            "biotype": "protein_coding",
                            "Exon": [
                                {"id": "ENSE1", "start": 1001, "end": 1015},
                                {"id": "ENSE2", "start": 1026, "end": 1040},
                            ],
                        }
                    ],
                }
            if "/sequence/id/ENSG00000141510" in url:
                return {"id": "ENSG00000141510", "molecule": "dna", "seq": "ACGT" * 10}
            raise AssertionError(f"Unexpected URL: {url}")

        res = EnsemblImportTool(requester=mock_req).run(spec)
        self.assertTrue(res.success)
        self.assertEqual(len(res.new_records), 1)
        rec = res.new_records[0]
        self.assertEqual(rec.name, "TP53_ENSG00000141510")
        self.assertFalse(rec.is_toggled_protein)
        self.assertEqual(len(rec.annotations), 1)
        self.assertEqual(rec.annotations[0].segments, [(1, 15), (26, 40)])

    def test_ensembl_protein_id_and_region_import(self) -> None:
        self.assertEqual(parse_ensembl_region("17:7,668,402-7,687,550"), ("17", 7668402, 7687550))

        # Protein ID
        _, spec_p, _ = build_import_job_spec(
            {
                "source": "ensembl",
                "payload": {"ensembl_id": "ENSP00000269305", "seq_type": "protein"},
            }
        )

        def mock_prot(url: str, _t: float):
            if "/lookup/id/" in url:
                return {"id": "ENSP00000269305", "species": "homo_sapiens"}
            return {"id": "ENSP00000269305", "molecule": "protein", "seq": "MEEPQSDPSV"}

        res_p = EnsemblImportTool(requester=mock_prot).run(spec_p)
        self.assertTrue(res_p.new_records[0].is_toggled_protein)
        self.assertEqual(res_p.new_records[0].molecule_type, "AA")

        # Region import
        _, spec_r, _ = build_import_job_spec(
            {
                "source": "ensembl",
                "payload": {"species": "Homo_sapiens", "region": "17:1001-1020"},
            }
        )

        def mock_reg(url: str, _t: float):
            if "/sequence/region/" in url:
                return {"seq": "ATGGAGGAGCCGCAGTCAGA"}
            if "/overlap/region/" in url:
                return [
                    {
                        "feature_type": "gene",
                        "id": "ENSG00000141510",
                        "external_name": "TP53",
                        "start": 1005,
                        "end": 1018,
                        "strand": -1,
                        "biotype": "protein_coding",
                    }
                ]
            raise AssertionError(f"Unexpected URL: {url}")

        res_r = EnsemblImportTool(requester=mock_reg).run(spec_r)
        self.assertTrue(res_r.success)
        self.assertEqual(len(res_r.new_records[0].annotations), 1)
        self.assertEqual(res_r.new_records[0].annotations[0].name, "TP53")
        self.assertEqual(res_r.new_records[0].annotations[0].start, 5)
        self.assertEqual(res_r.new_records[0].annotations[0].end, 18)

    def test_uniprot_entry_import_and_feature_mapping(self) -> None:
        sample_entry = {
            "primaryAccession": "P04637",
            "uniProtkbId": "P53_HUMAN",
            "organism": {"scientificName": "Homo sapiens"},
            "proteinDescription": {
                "recommendedName": {"fullName": {"value": "Cellular tumor antigen p53"}}
            },
            "sequence": {"value": "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAM"},
            "features": [
                {
                    "type": "Region",
                    "description": "Transcription activation (acidic)",
                    "location": {"start": {"value": 1}, "end": {"value": 20}},
                },
                {
                    "type": "Modified residue",
                    "description": "Phosphoserine",
                    "location": {"start": {"value": 15}, "end": {"value": 15}},
                },
            ],
        }
        rec_direct = parse_uniprot_entry_json(sample_entry)
        self.assertEqual(rec_direct.name, "P04637")
        self.assertTrue(rec_direct.is_toggled_protein)
        self.assertEqual(len(rec_direct.annotations), 2)
        self.assertEqual(rec_direct.annotations[0].name, "Transcription activation (acidic)")

        envelope = {
            "source": "uniprot",
            "page_url": "https://www.uniprot.org/uniprotkb/P04637/entry",
            "action": "open_new",
            "payload": {"accessions": ["P04637"]},
        }
        tool_id, spec, label = build_import_job_spec(envelope)
        self.assertEqual(tool_id, "uniprot")
        self.assertIn("P04637", label)

        res = UniProtImportTool(requester=lambda _u, _t: sample_entry).run(spec)
        self.assertTrue(res.success)
        self.assertEqual(len(res.new_records), 1)
        self.assertEqual(res.tabular_rows[0][1], "P53_HUMAN")

    def test_extension_manifest_icons_and_new_translators(self) -> None:
        repo_root = Path(__file__).resolve().parents[1]
        ext = repo_root / "browser-extension"
        manifest = json.loads((ext / "manifest.json").read_text(encoding="utf-8"))

        for sz in ("16", "32", "48", "128"):
            rel_icon = manifest["icons"][sz]
            self.assertTrue((ext / rel_icon).is_file(), f"Missing icon: {rel_icon}")

        cs = manifest["content_scripts"][0]
        self.assertIn("https://*.ensembl.org/*", cs["matches"])
        self.assertIn("https://www.uniprot.org/*", cs["matches"])
        self.assertIn("translators/ensembl.js", cs["js"])
        self.assertIn("translators/uniprot.js", cs["js"])
        self.assertTrue((ext / "popup" / "popup.css").is_file())


if __name__ == "__main__":
    unittest.main()
