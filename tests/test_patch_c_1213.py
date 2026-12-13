"""Tests for Patch C (12/13): Browser extension Replace/Append injection & selected NCBI BLAST hit import."""

from __future__ import annotations

import unittest
from pathlib import Path

from pybioedit.connector_imports import build_import_job_spec
from pybioedit.tools.local_blast import parse_blast_xml_hits, parse_blast_xml_hsp_details
from pybioedit.tools.remote.ncbi_blast import filter_blast_xml_by_accessions

REPO_ROOT = Path(__file__).resolve().parents[1]

TWO_HIT_BLAST_XML = """<?xml version="1.0"?>
<BlastOutput>
  <BlastOutput_iterations>
    <Iteration>
      <Iteration_query-def>Query1</Iteration_query-def>
      <Iteration_hits>
        <Hit>
          <Hit_id>gi|1|ref|NM_000546.6|</Hit_id>
          <Hit_def>TP53 mRNA</Hit_def>
          <Hit_accession>NM_000546</Hit_accession>
          <Hit_len>2500</Hit_len>
          <Hit_hsps>
            <Hsp>
              <Hsp_bit-score>200.0</Hsp_bit-score>
              <Hsp_evalue>1e-40</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>50</Hsp_query-to>
              <Hsp_hit-from>10</Hsp_hit-from>
              <Hsp_hit-to>59</Hsp_hit-to>
              <Hsp_query-frame>1</Hsp_query-frame>
              <Hsp_hit-frame>1</Hsp_hit-frame>
              <Hsp_identity>50</Hsp_identity>
              <Hsp_align-len>50</Hsp_align-len>
              <Hsp_qseq>ACGT</Hsp_qseq>
              <Hsp_midline>||||</Hsp_midline>
              <Hsp_hseq>ACGT</Hsp_hseq>
            </Hsp>
          </Hit_hsps>
        </Hit>
        <Hit>
          <Hit_id>gi|2|ref|NM_001126.4|</Hit_id>
          <Hit_def>Other gene</Hit_def>
          <Hit_accession>NM_001126</Hit_accession>
          <Hit_len>1800</Hit_len>
          <Hit_hsps>
            <Hsp>
              <Hsp_bit-score>150.0</Hsp_bit-score>
              <Hsp_evalue>1e-25</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>40</Hsp_query-to>
              <Hsp_hit-from>5</Hsp_hit-from>
              <Hsp_hit-to>44</Hsp_hit-to>
              <Hsp_query-frame>1</Hsp_query-frame>
              <Hsp_hit-frame>1</Hsp_hit-frame>
              <Hsp_identity>38</Hsp_identity>
              <Hsp_align-len>40</Hsp_align-len>
              <Hsp_qseq>ACGT</Hsp_qseq>
              <Hsp_midline>||||</Hsp_midline>
              <Hsp_hseq>ACGT</Hsp_hseq>
            </Hsp>
          </Hit_hsps>
        </Hit>
      </Iteration_hits>
    </Iteration>
  </BlastOutput_iterations>
</BlastOutput>
"""


class TestPatchC1213(unittest.TestCase):
    def test_filter_blast_xml_by_selected_accessions(self) -> None:
        filtered = filter_blast_xml_by_accessions(TWO_HIT_BLAST_XML, ["NM_000546.6"])
        details = parse_blast_xml_hsp_details(filtered)
        self.assertEqual(len(details), 1)
        self.assertEqual(details[0].hit_accession, "NM_000546")

        _anns, rows = parse_blast_xml_hits(filtered)
        self.assertEqual(len(rows), 1)

        # Empty selection keeps all hits
        unfiltered = filter_blast_xml_by_accessions(TWO_HIT_BLAST_XML, [])
        self.assertEqual(len(parse_blast_xml_hsp_details(unfiltered)), 2)

    def test_connector_imports_forwards_selected_accessions(self) -> None:
        tool_id, spec, _label = build_import_job_spec(
            {
                "source": "ncbi_blast",
                "payload": {
                    "rid": "TESTRID123",
                    "program": "blastn",
                    "selected_accessions": ["NM_000546.6", "NM_001126"],
                },
            }
        )
        self.assertEqual(tool_id, "ncbi_blast")
        self.assertEqual(spec.params["selected_accessions"], ["NM_000546.6", "NM_001126"])

    def test_browser_extension_replace_append_and_blast_selection_wiring(self) -> None:
        common_js = (REPO_ROOT / "browser-extension/translators/common.js").read_text(encoding="utf-8")
        self.assertIn("applyTextareaValue(", common_js)

        content_js = (REPO_ROOT / "browser-extension/content.js").read_text(encoding="utf-8")
        self.assertIn('msg.mode || "replace"', content_js)

        popup_html = (REPO_ROOT / "browser-extension/popup/popup.html").read_text(encoding="utf-8")
        self.assertIn('id="btn-append"', popup_html)

        popup_js = (REPO_ROOT / "browser-extension/popup/popup.js").read_text(encoding="utf-8")
        self.assertIn("supportsMultiple", popup_js)
        self.assertIn('doInject("append")', popup_js)

        nb_js = (REPO_ROOT / "browser-extension/translators/ncbi_blast.js").read_text(encoding="utf-8")
        self.assertIn("supportsMultiple: true", nb_js)
        self.assertIn("selected_accessions", nb_js)

        ucsc_js = (REPO_ROOT / "browser-extension/translators/ucsc.js").read_text(encoding="utf-8")
        self.assertIn("supportsMultiple: true", ucsc_js)


if __name__ == "__main__":
    unittest.main()
