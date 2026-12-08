"""Unit tests for NCBI Nucleotide/Protein and Addgene connector imports."""

from __future__ import annotations

import json
import unittest
from pathlib import Path

from pybioedit.connector_imports import build_import_job_spec
from pybioedit.io.registry import format_snapgene_bytes
from pybioedit.models import SequenceAnnotation, SequenceRecord
from pybioedit.tools.remote.addgene import AddgeneImportTool, extract_addgene_sequence_links
from pybioedit.tools.remote.ncbi_entrez import NcbiEntrezTool

SAMPLE_GENBANK_DNA = """LOCUS       NM_000546                 24 bp    mRNA    linear   PRI 01-JAN-2026
DEFINITION  Homo sapiens tumor protein p53 (TP53), mRNA.
ACCESSION   NM_000546
FEATURES             Location/Qualifiers
     CDS             1..24
                     /gene="TP53"
ORIGIN
        1 atggaggagc cgcagtcaga tcct
//
"""

SAMPLE_GENPEPT_AA = """LOCUS       NP_000537                 10 aa            linear   PRI 01-JAN-2026
DEFINITION  cellular tumor antigen p53 [Homo sapiens].
ACCESSION   NP_000537
FEATURES             Location/Qualifiers
     Region          1..10
                     /region_name="TAD1"
ORIGIN
        1 meepqsdpsv
//
"""

SAMPLE_ADDGENE_GBK = """LOCUS       pSpCas9_demo              30 bp    DNA     circular SYN 01-JAN-2026
DEFINITION  Cas9 expression plasmid.
FEATURES             Location/Qualifiers
     promoter        1..12
                     /label="U6_promoter"
ORIGIN
        1 gaattcgagc tcggtacccg gggatcctct
//
"""


class TestConnectorEntrezAndAddgene(unittest.TestCase):
    def test_ncbi_nuccore_import_with_subrange(self) -> None:
        envelope = {
            "source": "ncbi_nuccore",
            "page_url": "https://www.ncbi.nlm.nih.gov/nuccore/NM_000546.6?from=1&to=24&strand=1",
            "action": "open_new",
            "payload": {
                "db": "nuccore",
                "ids": ["NM_000546.6"],
                "seq_start": 1,
                "seq_stop": 24,
                "strand": "1",
            },
        }
        tool_id, spec, label = build_import_job_spec(envelope)
        self.assertEqual(tool_id, "ncbi_entrez")
        self.assertIn("NM_000546.6", label)

        seen_urls: list[str] = []

        def mock_req(url: str, _timeout: float) -> str:
            seen_urls.append(url)
            return SAMPLE_GENBANK_DNA

        tool = NcbiEntrezTool(requester=mock_req)
        res = tool.run(spec)

        self.assertTrue(res.success)
        self.assertEqual(len(res.new_records), 1)
        self.assertEqual(res.new_records[0].name, "NM_000546")
        self.assertFalse(res.new_records[0].is_toggled_protein)
        self.assertEqual(len(res.new_records[0].annotations), 1)
        self.assertIn("db=nuccore", seen_urls[0])
        self.assertIn("rettype=gbwithparts", seen_urls[0])
        self.assertIn("seq_start=1", seen_urls[0])
        self.assertIn("seq_stop=24", seen_urls[0])

    def test_ncbi_protein_import_marks_protein_records(self) -> None:
        envelope = {
            "source": "ncbi_protein",
            "page_url": "https://www.ncbi.nlm.nih.gov/protein/NP_000537.3",
            "action": "open_new",
            "payload": {"db": "protein", "ids": ["NP_000537.3"]},
        }
        tool_id, spec, label = build_import_job_spec(envelope)
        self.assertEqual(tool_id, "ncbi_entrez")
        self.assertIn("Protein", label)

        seen_urls: list[str] = []

        def mock_req(url: str, _timeout: float) -> str:
            seen_urls.append(url)
            return SAMPLE_GENPEPT_AA

        tool = NcbiEntrezTool(requester=mock_req)
        res = tool.run(spec)

        self.assertTrue(res.success)
        self.assertEqual(len(res.new_records), 1)
        rec = res.new_records[0]
        self.assertTrue(rec.is_toggled_protein)
        self.assertEqual(rec.molecule_type, "AA")
        self.assertEqual(len(rec.annotations), 1)
        self.assertEqual(rec.annotations[0].name, "TAD1")
        self.assertEqual(rec.annotations[0].label, "TAD1")
        self.assertIn("db=protein", seen_urls[0])
        self.assertIn("rettype=gp", seen_urls[0])

    def test_addgene_direct_genbank_url_import(self) -> None:
        envelope = {
            "source": "addgene",
            "page_url": "https://www.addgene.org/50005/",
            "action": "open_new",
            "payload": {
                "plasmid_id": "50005",
                "name": "PX459_V2",
                "genbank_url": "https://media.addgene.org/snapgene-media/v2/sequences/50005.gbk",
            },
        }
        tool_id, spec, label = build_import_job_spec(envelope)
        self.assertEqual(tool_id, "addgene")
        self.assertIn("PX459_V2", label)

        tool = AddgeneImportTool(requester=lambda _u, _t: SAMPLE_ADDGENE_GBK.encode("utf-8"))
        res = tool.run(spec)

        self.assertTrue(res.success)
        self.assertEqual(len(res.new_records), 1)
        rec = res.new_records[0]
        self.assertEqual(rec.topology, "circular")
        self.assertIn("Addgene #50005", rec.description)
        self.assertEqual(len(rec.annotations), 1)

    def test_addgene_discovers_links_from_sequences_page_and_parses_snapgene(self) -> None:
        html = """
        <html><body>
          <a class="snapgene-file-download" href="https://media.addgene.org/snapgene-media/50005.dna">SnapGene</a>
        </body></html>
        """
        gbk_links, dna_links = extract_addgene_sequence_links(html, "https://www.addgene.org/50005/sequences/")
        self.assertEqual(gbk_links, [])
        self.assertEqual(dna_links, ["https://media.addgene.org/snapgene-media/50005.dna"])

        sample_rec = SequenceRecord.from_str(
            "PX459",
            "GAATTCGAGCTCGGTACCCGGGGATCCTCT",
            topology="circular",
            annotations=[SequenceAnnotation(label="U6", name="U6", start=1, end=12, category="Promoter")],
        )
        dna_bytes = format_snapgene_bytes(sample_rec)

        def mock_req(url: str, _timeout: float) -> bytes:
            if url.endswith("/sequences/"):
                return html.encode("utf-8")
            if url.endswith(".dna"):
                return dna_bytes
            raise AssertionError(f"Unexpected URL: {url}")

        envelope = {
            "source": "addgene",
            "page_url": "https://www.addgene.org/50005/",
            "action": "open_new",
            "payload": {
                "plasmid_id": "50005",
                "name": "PX459",
                "sequences_page_url": "https://www.addgene.org/50005/sequences/",
            },
        }
        _, spec, _ = build_import_job_spec(envelope)
        res = AddgeneImportTool(requester=mock_req).run(spec)

        self.assertTrue(res.success)
        self.assertEqual(len(res.new_records), 1)
        self.assertEqual(res.new_records[0].sequence_str, "GAATTCGAGCTCGGTACCCGGGGATCCTCT")
        self.assertEqual(len(res.new_records[0].annotations), 1)

    def test_addgene_login_wall_raises_helpful_error(self) -> None:
        envelope = {
            "source": "addgene",
            "page_url": "https://www.addgene.org/24218/",
            "action": "open_new",
            "payload": {"plasmid_id": "24218"},
        }
        _, spec, _ = build_import_job_spec(envelope)
        tool = AddgeneImportTool(
            requester=lambda _u, _t: b"<html><body>Please log in to download sequence data.</body></html>"
        )
        with self.assertRaises(RuntimeError) as ctx:
            tool.run(spec)
        self.assertIn("login", str(ctx.exception).lower())

    def test_addgene_browser_prefetched_snapgene_b64_and_fasta(self) -> None:
        import base64

        sample_rec = SequenceRecord.from_str(
            "PX459",
            "GAATTCGAGCTCGGTACCCGGGGATCCTCT",
            topology="circular",
            annotations=[SequenceAnnotation(label="U6", name="U6", start=1, end=12, category="Promoter")],
        )
        b64 = base64.b64encode(format_snapgene_bytes(sample_rec)).decode("ascii")
        envelope = {
            "source": "addgene",
            "page_url": "https://www.addgene.org/50005/",
            "action": "open_new",
            "payload": {"plasmid_id": "50005", "name": "PX459", "snapgene_b64": b64},
        }
        _, spec, _ = build_import_job_spec(envelope)
        # Requester must not be called when browser already fetched the sequence
        res = AddgeneImportTool(requester=lambda _u, _t: (_ for _ in ()).throw(AssertionError("Should not fetch"))).run(spec)
        self.assertTrue(res.success)
        self.assertEqual(res.new_records[0].sequence_str, "GAATTCGAGCTCGGTACCCGGGGATCCTCT")

    def test_extension_manifest_registers_entrez_and_addgene_translators(self) -> None:
        repo_root = Path(__file__).resolve().parents[1]
        manifest = json.loads((repo_root / "browser-extension" / "manifest.json").read_text(encoding="utf-8"))
        self.assertIn("https://*.addgene.org/*", manifest["host_permissions"])
        cs = manifest["content_scripts"][0]
        self.assertIn("https://www.ncbi.nlm.nih.gov/*", cs["matches"])
        self.assertIn("https://www.addgene.org/*", cs["matches"])
        self.assertIn("translators/ncbi_entrez.js", cs["js"])
        self.assertIn("translators/addgene.js", cs["js"])


if __name__ == "__main__":
    unittest.main()
