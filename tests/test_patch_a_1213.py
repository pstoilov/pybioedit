"""Tests for Patch A (12/13): unaltered RNAfold T/U, auto seq-type inference, toolbar color scheme, BLAST Subj Len & large-subject range fetch."""

from __future__ import annotations

import unittest
from pathlib import Path

from pybioedit.models import SequenceRecord, infer_sequence_type
from pybioedit.tools.local_blast import parse_blast_xml_hits, parse_blast_xml_hsp_details
from pybioedit.tools.remote.ncbi_blast import fetch_ncbi_subject_record
from pybioedit.tools.vienna_rna import sanitize_rna_sequence

REPO_ROOT = Path(__file__).resolve().parents[1]

SAMPLE_BLAST_XML = """<?xml version="1.0"?>
<BlastOutput>
  <BlastOutput_iterations>
    <Iteration>
      <Iteration_query-def>Query1</Iteration_query-def>
      <Iteration_hits>
        <Hit>
          <Hit_id>gi|1|ref|NC_000001.11|</Hit_id>
          <Hit_def>Homo sapiens chromosome 1</Hit_def>
          <Hit_accession>NC_000001</Hit_accession>
          <Hit_len>248956422</Hit_len>
          <Hit_hsps>
            <Hsp>
              <Hsp_bit-score>200.5</Hsp_bit-score>
              <Hsp_evalue>1e-50</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>100</Hsp_query-to>
              <Hsp_hit-from>50000</Hsp_hit-from>
              <Hsp_hit-to>50099</Hsp_hit-to>
              <Hsp_query-frame>1</Hsp_query-frame>
              <Hsp_hit-frame>1</Hsp_hit-frame>
              <Hsp_identity>98</Hsp_identity>
              <Hsp_align-len>100</Hsp_align-len>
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

SAMPLE_GB = """LOCUS       NC_000001                200 bp    DNA     linear   PRI 01-JAN-2026
DEFINITION  Homo sapiens chromosome 1 subregion.
ACCESSION   NC_000001
ORIGIN
        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt
//
"""


class TestPatchA1213(unittest.TestCase):
    def test_sanitize_rna_sequence_preserves_dna_t_and_rna_u(self) -> None:
        self.assertEqual(sanitize_rna_sequence("atgc-uN"), "ATGCUN")
        self.assertEqual(sanitize_rna_sequence("gggaaacccuuu"), "GGGAAACCCUUU")
        self.assertEqual(sanitize_rna_sequence("gggaaacccttt"), "GGGAAACCCTTT")

    def test_infer_sequence_type_dna_vs_protein(self) -> None:
        dna_recs = [SequenceRecord.from_str("D1", "ACGTACGT--NNTTAA")]
        aa_recs = [SequenceRecord.from_str("P1", "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAM")]
        self.assertEqual(infer_sequence_type(dna_recs), "DNA")
        self.assertEqual(infer_sequence_type(aa_recs), "AA")

        explicit_prot = SequenceRecord.from_str("P2", "ACGTA")
        explicit_prot.molecule_type = "PROTEIN"
        self.assertEqual(infer_sequence_type([explicit_prot]), "AA")

    def test_blast_xml_parses_hit_len_and_large_subject_uses_flanked_efetch(self) -> None:
        details = parse_blast_xml_hsp_details(SAMPLE_BLAST_XML)
        self.assertEqual(len(details), 1)
        self.assertEqual(details[0].hit_len, 248956422)

        _anns, rows = parse_blast_xml_hits(SAMPLE_BLAST_XML)
        self.assertEqual(rows[0][2], 248956422)

        requested_urls: list[str] = []

        def fake_req(url: str, _data, _timeout: float) -> str:
            requested_urls.append(url)
            return SAMPLE_GB

        rec = fetch_ncbi_subject_record(details[0], program="blastn", requester=fake_req, flank_bp=1000)
        self.assertEqual(len(requested_urls), 1)
        self.assertIn("seq_start=49000", requested_urls[0])
        self.assertIn("seq_stop=51099", requested_urls[0])
        self.assertEqual(rec.annotations[-1].start, 1001)
        self.assertEqual(rec.annotations[-1].end, 1100)

    def test_main_window_has_color_scheme_combo_and_auto_detect(self) -> None:
        mw_src = (REPO_ROOT / "src/pybioedit/ui_qt/main_window.py").read_text(encoding="utf-8")
        self.assertIn("from ..config.themes import AA_COLOR_SCHEMES, NUC_COLOR_SCHEMES", mw_src)
        self.assertIn("infer_sequence_type", mw_src.splitlines()[42])
        self.assertIn("self.color_scheme_combo = QComboBox", mw_src)
        self.assertIn("def _apply_detected_seq_type(", mw_src)
        self.assertIn("self.preferences.nuc_scheme", mw_src)
        self.assertIn("self.preferences.aa_scheme", mw_src)
        self.assertNotIn("nuc_color_scheme", mw_src)
        self.assertNotIn("aa_color_scheme", mw_src)


if __name__ == "__main__":
    unittest.main()
