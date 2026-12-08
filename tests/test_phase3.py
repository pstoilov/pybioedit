"""Unit tests for Phase 3: Unified Tool Runner, Local BLAST+, Primer3, pLannotate, NCBI BLAST & UCSC API."""

from __future__ import annotations

import os
from pathlib import Path
import stat
import sys
import tempfile
import threading
import unittest

from pybioedit.models import SequenceAnnotation, SequenceRecord
from pybioedit.tools import (
    NcbiBlastOnlineTool,
    ToolCancelledError,
    ToolJobSpec,
    UcscGenomeBrowserTool,
    create_default_tool_registry,
    extract_primers_from_primer3_dict,
    parse_blast_xml_hits,
    parse_qblast_rid_info,
    parse_qblast_status,
    run_cancellable_subprocess,
)


class TestPhase3ToolsAndApis(unittest.TestCase):
    def test_default_registry_contains_all_local_and_remote_tools(self) -> None:
        reg = create_default_tool_registry()
        local_ids = {p.tool_id for p in reg.local_plugins()}
        remote_ids = {p.tool_id for p in reg.remote_plugins()}
        self.assertEqual(
            local_ids,
            {"mafft", "muscle", "clustalo", "blastn", "primer3_core", "plannotate", "viennarna"},
        )
        self.assertEqual(remote_ids, {"ncbi_blast", "ucsc_api", "ncbi_entrez", "addgene", "ensembl", "uniprot"})

    def test_cancellable_subprocess_raises_on_cancel_event(self) -> None:
        cancel_ev = threading.Event()
        cancel_ev.set()
        with self.assertRaises(ToolCancelledError):
            run_cancellable_subprocess(
                [sys.executable, "-c", "import time; time.sleep(5)"],
                cancel_event=cancel_ev,
            )

    def test_local_blast_xml_parsing_and_execution(self) -> None:
        sample_xml = """<?xml version="1.0"?>
<BlastOutput>
  <BlastOutput_iterations>
    <Iteration>
      <Iteration_query-def>QueryPlasmid</Iteration_query-def>
      <Iteration_hits>
        <Hit>
          <Hit_id>gnl|BL_ORD_ID|0</Hit_id>
          <Hit_def>AmpR_gene beta-lactamase</Hit_def>
          <Hit_accession>AmpR_gene</Hit_accession>
          <Hit_hsps>
            <Hsp>
              <Hsp_bit-score>180.5</Hsp_bit-score>
              <Hsp_evalue>1.2e-45</Hsp_evalue>
              <Hsp_query-from>10</Hsp_query-from>
              <Hsp_query-to>110</Hsp_query-to>
              <Hsp_hit-from>1</Hsp_hit-from>
              <Hsp_hit-to>101</Hsp_hit-to>
              <Hsp_query-frame>1</Hsp_query-frame>
              <Hsp_identity>98</Hsp_identity>
              <Hsp_align-len>101</Hsp_align-len>
            </Hsp>
          </Hit_hsps>
        </Hit>
      </Iteration_hits>
    </Iteration>
  </BlastOutput_iterations>
</BlastOutput>"""
        ann_map, rows = parse_blast_xml_hits(sample_xml, max_evalue=1e-5)
        self.assertEqual(len(ann_map["QueryPlasmid"]), 1)
        self.assertEqual(ann_map["QueryPlasmid"][0].category, "BLAST Hit")
        self.assertEqual(len(rows), 1)

        reg = create_default_tool_registry()
        blast_tool = reg.get("blastn")
        with tempfile.TemporaryDirectory() as tmp:
            mock_blast = Path(tmp) / ("blastn.bat" if os.name == "nt" else "blastn")
            xml_file = Path(tmp) / "fixture.xml"
            xml_file.write_text(sample_xml, encoding="utf-8")
            if os.name == "nt":
                mock_blast.write_text(
                    f'@echo off\npython -c "import sys, shutil; args=sys.argv[1:]; '
                    f'outp=args[args.index(\'-out\')+1]; shutil.copyfile(r\'{xml_file}\', outp)" %*\n',
                    encoding="utf-8",
                )
            else:
                mock_blast.write_text(
                    "#!/usr/bin/env python3\n"
                    "import shutil, sys\n"
                    "args = sys.argv[1:]\n"
                    "outp = args[args.index('-out') + 1]\n"
                    f"shutil.copyfile({str(xml_file)!r}, outp)\n",
                    encoding="utf-8",
                )
                mock_blast.chmod(mock_blast.stat().st_mode | stat.S_IEXEC)

            q_rec = SequenceRecord.from_str("QueryPlasmid", "ATGC" * 40)
            res = blast_tool.run(
                ToolJobSpec(
                    tool_id="blastn",
                    records=[q_rec],
                    params={
                        "executable_override": str(mock_blast),
                        "db_path": str(Path(tmp) / "dummy_db"),
                        "evalue": 1e-5,
                    },
                )
            )
            self.assertTrue(res.success)
            self.assertEqual(len(res.added_annotations["QueryPlasmid"]), 1)

    def test_primer3_and_plannotate_plugins(self) -> None:
        mock_boulder = {
            "PRIMER_LEFT_0": "5,20",
            "PRIMER_RIGHT_0": "140,20",
            "PRIMER_LEFT_0_SEQUENCE": "ATGGTGCATCTGACTCCTGA",
            "PRIMER_RIGHT_0_SEQUENCE": "CTCACCACCAACTTCATCCA",
            "PRIMER_LEFT_0_TM": "60.2",
            "PRIMER_RIGHT_0_TM": "59.8",
            "PRIMER_LEFT_0_GC_PERCENT": "55.0",
            "PRIMER_RIGHT_0_GC_PERCENT": "50.0",
            "PRIMER_PAIR_0_PRODUCT_SIZE": "136",
        }
        anns, rows = extract_primers_from_primer3_dict(mock_boulder, "HBB_Template")
        self.assertEqual(len(anns), 2)
        self.assertEqual(len(rows), 1)
        self.assertEqual(anns[0].category, "Primer site")

        from pybioedit.io.alignment_io import format_genbank

        sample_annotated = SequenceRecord.from_str(
            "pUC19_test",
            "ATGC" * 50,
            topology="circular",
            annotations=[
                SequenceAnnotation(
                    label="lacZ_alpha",
                    name="lacZ",
                    start=10,
                    end=90,
                    category="CDS",
                    strand="+",
                )
            ],
        )
        gb_fixture = format_genbank([sample_annotated])
        reg = create_default_tool_registry()
        plann = reg.get("plannotate")
        with tempfile.TemporaryDirectory() as tmp:
            gb_path = Path(tmp) / "fixture.gbk"
            gb_path.write_text(gb_fixture, encoding="utf-8")
            mock_plann = Path(tmp) / ("plannotate.bat" if os.name == "nt" else "plannotate")
            if os.name == "nt":
                mock_plann.write_text(
                    f'@echo off\npython -c "import os, shutil, sys; args=sys.argv[1:]; '
                    f'od=args[args.index(\'-o\')+1]; fn=args[args.index(\'-f\')+1]; '
                    f'shutil.copyfile(r\'{gb_path}\', os.path.join(od, fn+\'.gbk\'))" %*\n',
                    encoding="utf-8",
                )
            else:
                mock_plann.write_text(
                    "#!/usr/bin/env python3\n"
                    "import os, shutil, sys\n"
                    "args = sys.argv[1:]\n"
                    "od = args[args.index('-o') + 1]\n"
                    "fn = args[args.index('-f') + 1]\n"
                    f"shutil.copyfile({str(gb_path)!r}, os.path.join(od, fn + '.gbk'))\n",
                    encoding="utf-8",
                )
                mock_plann.chmod(mock_plann.stat().st_mode | stat.S_IEXEC)

            rec = SequenceRecord.from_str("pUC19_test", "ATGC" * 50, topology="circular")
            res = plann.run(
                ToolJobSpec(
                    tool_id="plannotate",
                    records=[rec],
                    params={"executable_override": str(mock_plann)},
                )
            )
            self.assertTrue(res.success)
            self.assertEqual(res.added_annotations["pUC19_test"][0].name, "lacZ")

    def test_ncbi_qblast_and_ucsc_remote_clients(self) -> None:
        put_html = "RID = TEST987654\nRTOE = 1\n"
        rid, rtoe = parse_qblast_rid_info(put_html)
        self.assertEqual((rid, rtoe), ("TEST987654", 1))
        self.assertEqual(parse_qblast_status("Status=READY"), "READY")

        sample_xml = """<?xml version="1.0"?>
<BlastOutput>
  <BlastOutput_iterations>
    <Iteration>
      <Iteration_query-def>Homo_sapiens_HBB</Iteration_query-def>
      <Iteration_hits>
        <Hit>
          <Hit_id>NM_000518.5</Hit_id>
          <Hit_def>Homo sapiens HBB mRNA</Hit_def>
          <Hit_accession>NM_000518</Hit_accession>
          <Hit_hsps>
            <Hsp>
              <Hsp_bit-score>152.0</Hsp_bit-score>
              <Hsp_evalue>3.4e-35</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>81</Hsp_query-to>
              <Hsp_hit-from>51</Hsp_hit-from>
              <Hsp_hit-to>131</Hsp_hit-to>
              <Hsp_query-frame>1</Hsp_query-frame>
              <Hsp_identity>81</Hsp_identity>
              <Hsp_align-len>81</Hsp_align-len>
            </Hsp>
          </Hit_hsps>
        </Hit>
      </Iteration_hits>
    </Iteration>
  </BlastOutput_iterations>
</BlastOutput>"""

        def fake_http(url: str, data: bytes | None, timeout: float) -> str:
            if data is not None:
                return put_html
            if "FORMAT_OBJECT=SearchInfo" in url:
                return "Status=READY"
            return sample_xml

        client = NcbiBlastOnlineTool(requester=fake_http)
        rec = SequenceRecord.from_str("Homo_sapiens_HBB", "ATG" * 27)
        res = client.run(
            ToolJobSpec(tool_id="ncbi_blast", records=[rec], params={"poll_interval_sec": 0.05})
        )
        self.assertTrue(res.success)
        self.assertEqual(len(res.added_annotations["Homo_sapiens_HBB"]), 1)

        def fake_ucsc(url: str, timeout: float) -> dict:
            if "/getData/sequence?" in url:
                return {"dna": "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAAC"}
            return {
                "ncbiRefSeq": [
                    {
                        "name": "NM_000518.5",
                        "name2": "HBB",
                        "strand": "-",
                        "txStart": 100,
                        "txEnd": 160,
                        "exonStarts": "100,140,",
                        "exonEnds": "120,160,",
                    }
                ]
            }

        ucsc = UcscGenomeBrowserTool(fetcher=fake_ucsc)
        ucsc_res = ucsc.run(
            ToolJobSpec(
                tool_id="ucsc_api",
                records=[],
                params={"genome": "hg38", "chrom": "chr11", "start": 101, "end": 160, "track": "ncbiRefSeq"},
            )
        )
        self.assertTrue(ucsc_res.success)
        self.assertEqual(ucsc_res.new_records[0].annotations[0].segments, [(1, 20), (41, 60)])




    def test_ssl_context_builder_and_windows_store_loading(self) -> None:
        import ssl
        from unittest.mock import patch
        from pybioedit.tools.remote.ssl_context import build_ssl_context

        ctx = build_ssl_context(verify_ssl=True)
        self.assertIsInstance(ctx, ssl.SSLContext)
        self.assertEqual(ctx.verify_mode, ssl.CERT_REQUIRED)

        # Simulate Windows os.name == 'nt' with ssl.enum_certificates
        fake_calls: list[str] = []

        def fake_enum(store_name: str):
            fake_calls.append(store_name)
            return []

        with patch("os.name", "nt"), patch.object(ssl, "enum_certificates", fake_enum, create=True):
            win_ctx = build_ssl_context(verify_ssl=True)
            self.assertIsInstance(win_ctx, ssl.SSLContext)
            self.assertEqual(fake_calls[-3:], ["ROOT", "CA", "AuthRoot"])

        # Verify automatic fallback when SSLCertVerificationError occurs
        import io
        from urllib.error import URLError
        from urllib.request import Request
        from pybioedit.tools.remote.ssl_context import urlopen_with_ssl_fallback

        class _FakeResp(io.BytesIO):
            def __enter__(self):
                return self
            def __exit__(self, *args):
                self.close()

        call_count = {"n": 0}
        def fake_urlopen(req, timeout=30.0, context=None):
            call_count["n"] += 1
            if call_count["n"] == 1:
                raise URLError(ssl.SSLCertVerificationError(1, "unable to get local issuer certificate"))
            return _FakeResp(b'{"dna": "ACGT"}')

        with patch("pybioedit.tools.remote.ssl_context.urlopen", fake_urlopen):
            payload = urlopen_with_ssl_fallback(Request("https://api.genome.ucsc.edu/test"))
            self.assertEqual(payload, b'{"dna": "ACGT"}')
            self.assertEqual(call_count["n"], 2)


if __name__ == "__main__":
    unittest.main()
