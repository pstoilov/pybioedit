"""Unit tests for Patch C: NCBI Gene translator/ELink resolver and Firefox .xpi packaging."""

from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
import zipfile
from pathlib import Path

from pybioedit.connector_imports import build_import_job_spec
from pybioedit.tools.remote.ncbi_entrez import NcbiEntrezTool

SAMPLE_GENBANK = """LOCUS       NM_000344               15 bp    mRNA    linear   PRI 01-JAN-2026
DEFINITION  Homo sapiens survival of motor neuron 1, telomeric (SMN1), mRNA.
ACCESSION   NM_000344
FEATURES             Location/Qualifiers
     CDS             1..15
                     /gene="SMN1"
ORIGIN
        1 atggcgatga gcagc
//
"""


class TestNcbiGeneAndFirefoxExtension(unittest.TestCase):
    def test_ncbi_gene_import_elink_refseq_rna_to_efetch(self) -> None:
        envelope = {
            "source": "ncbi_gene",
            "page_url": "https://www.ncbi.nlm.nih.gov/gene/?term=smn1+human",
            "action": "open_new",
            "payload": {"gene_ids": ["6606"], "link_mode": "refseq_rna"},
        }
        tool_id, spec, title = build_import_job_spec(envelope)
        self.assertEqual(tool_id, "ncbi_entrez")
        self.assertIn("#6606", title)

        calls: list[str] = []

        def mock_req(url: str, _timeout: float) -> str:
            calls.append(url)
            if "elink.fcgi" in url and "gene_nuccore_refseqrna" in url:
                return json.dumps(
                    {
                        "linksets": [
                            {
                                "linksetdbs": [
                                    {"linkname": "gene_nuccore_refseqrna", "links": ["189027141"]}
                                ]
                            }
                        ]
                    }
                )
            if "efetch.fcgi" in url and "id=189027141" in url:
                return SAMPLE_GENBANK
            raise AssertionError(f"Unexpected URL: {url}")

        res = NcbiEntrezTool(requester=mock_req).run(spec)
        self.assertTrue(res.success)
        self.assertEqual(len(res.new_records), 1)
        self.assertEqual(res.new_records[0].name, "NM_000344")
        self.assertEqual(len(res.new_records[0].annotations), 1)
        self.assertEqual(len(calls), 2)

    def test_ncbi_gene_elink_falls_back_to_refseqgene(self) -> None:
        _, spec, _ = build_import_job_spec(
            {"source": "ncbi_gene", "payload": {"gene_ids": ["6606"]}}
        )

        def mock_req(url: str, _timeout: float) -> str:
            if "gene_nuccore_refseqrna" in url:
                return json.dumps({"linksets": [{"linksetdbs": []}]})
            if "gene_nuccore_refseqgene" in url:
                return json.dumps(
                    {"linksets": [{"linksetdbs": [{"links": ["999888"]}]}]}
                )
            if "efetch.fcgi" in url and "id=999888" in url:
                return SAMPLE_GENBANK
            raise AssertionError(f"Unexpected URL: {url}")

        res = NcbiEntrezTool(requester=mock_req).run(spec)
        self.assertTrue(res.success)
        self.assertEqual(len(res.new_records), 1)

    def test_manifest_includes_ncbi_gene_and_firefox_packager_builds_valid_xpi(self) -> None:
        repo_root = Path(__file__).resolve().parents[1]
        ext_dir = repo_root / "browser-extension"
        manifest = json.loads((ext_dir / "manifest.json").read_text(encoding="utf-8"))
        js_list = manifest["content_scripts"][0]["js"]
        self.assertIn("translators/ncbi_gene.js", js_list)
        self.assertTrue((ext_dir / "translators" / "ncbi_gene.js").is_file())

        script_path = repo_root / "scripts" / "build_extension.py"
        spec = importlib.util.spec_from_file_location("build_extension", script_path)
        mod = importlib.util.module_from_spec(spec)
        assert spec and spec.loader
        spec.loader.exec_module(mod)

        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp)
            artifacts = mod.package_extension(ext_dir, out_dir, target="all")
            self.assertEqual(len(artifacts), 2)
            chrome_zip = next(p for p in artifacts if p.suffix == ".zip")
            firefox_xpi = next(p for p in artifacts if p.suffix == ".xpi")

            with zipfile.ZipFile(chrome_zip, "r") as zc:
                c_man = json.loads(zc.read("manifest.json").decode("utf-8"))
                self.assertEqual(c_man["background"].get("service_worker"), "background.js")
                self.assertIn("translators/ncbi_gene.js", zc.namelist())
                self.assertIn("icons/icon128.png", zc.namelist())

            with zipfile.ZipFile(firefox_xpi, "r") as zf:
                f_man = json.loads(zf.read("manifest.json").decode("utf-8"))
                self.assertEqual(f_man["background"].get("scripts"), ["background.js"])
                self.assertNotIn("service_worker", f_man["background"])
                gecko = f_man["browser_specific_settings"]["gecko"]
                self.assertEqual(gecko["id"], "connector@pybioedit.org")
                self.assertEqual(gecko["strict_min_version"], "142.0")
                self.assertEqual(gecko["data_collection_permissions"], {"required": ["none"]})
                self.assertNotIn("gecko_android", f_man["browser_specific_settings"])
                self.assertIn("translators/ncbi_gene.js", zf.namelist())


if __name__ == "__main__":
    unittest.main()
