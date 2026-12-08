"""Unit tests for browser connector import translation and RID/UCSC remote execution."""

from __future__ import annotations

import unittest

from pybioedit.connector_imports import build_import_job_spec
from pybioedit.tools.remote.ncbi_blast import NcbiBlastOnlineTool
from pybioedit.tools.remote.ucsc_api import UcscGenomeBrowserTool

SAMPLE_BLAST_XML = """<?xml version="1.0"?>
<BlastOutput>
  <BlastOutput_program>blastn</BlastOutput_program>
  <BlastOutput_iterations>
    <Iteration>
      <Iteration_query-def>TP53_query</Iteration_query-def>
      <Iteration_hits>
        <Hit>
          <Hit_id>ref|NM_000546.6|</Hit_id>
          <Hit_def>Homo sapiens tumor protein p53 (TP53), mRNA</Hit_def>
          <Hit_accession>NM_000546</Hit_accession>
          <Hit_hsps>
            <Hsp>
              <Hsp_bit-score>180.5</Hsp_bit-score>
              <Hsp_evalue>1.2e-45</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>20</Hsp_query-to>
              <Hsp_hit-from>101</Hsp_hit-from>
              <Hsp_hit-to>120</Hsp_hit-to>
              <Hsp_identity>20</Hsp_identity>
              <Hsp_align-len>20</Hsp_align-len>
              <Hsp_qseq>ATGGAGGAGCCGCAGTCAGA</Hsp_qseq>
              <Hsp_hseq>ATGGAGGAGCCGCAGTCAGA</Hsp_hseq>
              <Hsp_midline>||||||||||||||||||||</Hsp_midline>
            </Hsp>
          </Hit_hsps>
        </Hit>
      </Iteration_hits>
    </Iteration>
  </BlastOutput_iterations>
</BlastOutput>
"""


class TestConnectorImports(unittest.TestCase):
    def test_ncbi_blast_import_fetches_existing_rid_without_put(self) -> None:
        envelope = {
            "source": "ncbi_blast",
            "page_url": "https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID=RID999888",
            "action": "open_new",
            "payload": {"rid": "RID999888", "program": "blastn"},
        }
        tool_id, spec, label = build_import_job_spec(envelope)
        self.assertEqual(tool_id, "ncbi_blast")
        self.assertEqual(spec.params["rid"], "RID999888")
        self.assertIn("RID999888", label)

        calls: list[tuple[str, bytes | None]] = []

        def mock_requester(url: str, data: bytes | None, _timeout: float) -> str:
            calls.append((url, data))
            if "FORMAT_OBJECT=SearchInfo" in url:
                return "Status=READY\nThereAreHits=yes\n"
            if "FORMAT_TYPE=XML" in url:
                return SAMPLE_BLAST_XML
            raise AssertionError(f"Unexpected request: {url}")

        tool = NcbiBlastOnlineTool(requester=mock_requester)
        result = tool.run(spec)

        self.assertTrue(result.success)
        # Verify CMD=Put was never issued (no POST body)
        self.assertTrue(all(body is None for _u, body in calls))
        self.assertEqual(len(result.tabular_rows), 1)
        self.assertEqual(result.tabular_rows[0][0], "TP53_query")
        self.assertIn("TP53", result.tabular_rows[0][-1])

    def test_ucsc_import_fetches_sequence_and_visible_tracks(self) -> None:
        envelope = {
            "source": "ucsc",
            "page_url": "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chr11:5225464-5225483",
            "action": "open_new",
            "payload": {
                "db": "hg38",
                "chrom": "chr11",
                "start": 5225464,
                "end": 5225483,
                "visible_tracks": ["ncbiRefSeq", "cpgIslandExt"],
            },
        }
        tool_id, spec, label = build_import_job_spec(envelope)
        self.assertEqual(tool_id, "ucsc_api")
        self.assertEqual(spec.params["genome"], "hg38")
        self.assertEqual(spec.params["tracks"], ["ncbiRefSeq", "cpgIslandExt"])
        self.assertIn("chr11:5225464-5225483", label)

        def mock_fetcher(url: str, _timeout: float) -> dict:
            if "/getData/sequence" in url:
                return {"dna": "ATGGTGCATCTGACTCCTGA"}
            if "track=ncbiRefSeq" in url:
                return {
                    "ncbiRefSeq": [
                        {
                            "name2": "HBB",
                            "strand": "-",
                            "txStart": 5225463,
                            "txEnd": 5225483,
                            "exonStarts": "5225463,",
                            "exonEnds": "5225483,",
                        }
                    ]
                }
            return {"cpgIslandExt": []}

        tool = UcscGenomeBrowserTool(fetcher=mock_fetcher)
        result = tool.run(spec)

        self.assertTrue(result.success)
        self.assertEqual(len(result.new_records), 1)
        rec = result.new_records[0]
        self.assertEqual(rec.sequence_str, "ATGGTGCATCTGACTCCTGA")
        self.assertEqual(len(rec.annotations), 1)
        self.assertEqual(rec.annotations[0].name, "HBB")

    def test_invalid_payloads_raise_value_error(self) -> None:
        with self.assertRaises(ValueError):
            build_import_job_spec({"source": "ncbi_blast", "payload": {}})
        with self.assertRaises(ValueError):
            build_import_job_spec({"source": "ucsc", "payload": {"db": "hg38"}})
        with self.assertRaises(ValueError):
            build_import_job_spec({"source": "unknown_site", "payload": {}})


if __name__ == "__main__":
    unittest.main()
