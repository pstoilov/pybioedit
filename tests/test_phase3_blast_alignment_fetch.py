"""Unit tests for Step 1: BLAST HSP alignment extraction & NCBI EFetch annotated subject retrieval."""

from __future__ import annotations

import unittest

from pybioedit.tools import (
    fetch_ncbi_subject_record,
    fetch_ncbi_subject_records,
    parse_blast_xml_hits,
    parse_blast_xml_hsp_details,
)

SAMPLE_BLAST_XML = """<?xml version="1.0"?>
<BlastOutput>
  <BlastOutput_iterations>
    <Iteration>
      <Iteration_query-def>MyQuery</Iteration_query-def>
      <Iteration_hits>
        <Hit>
          <Hit_id>gi|12345|ref|NM_001001.1|</Hit_id>
          <Hit_def>Homo sapiens test gene mRNA</Hit_def>
          <Hit_accession>NM_001001</Hit_accession>
          <Hit_hsps>
            <Hsp>
              <Hsp_bit-score>92.5</Hsp_bit-score>
              <Hsp_evalue>1.2e-18</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>20</Hsp_query-to>
              <Hsp_hit-from>11</Hsp_hit-from>
              <Hsp_hit-to>30</Hsp_hit-to>
              <Hsp_query-frame>1</Hsp_query-frame>
              <Hsp_hit-frame>1</Hsp_hit-frame>
              <Hsp_identity>19</Hsp_identity>
              <Hsp_align-len>20</Hsp_align-len>
              <Hsp_qseq>ACGTACGTACGTACGTACGT</Hsp_qseq>
              <Hsp_hseq>ACGTACGTACGTACGTACGA</Hsp_hseq>
              <Hsp_midline>||||||||||||||||||| </Hsp_midline>
            </Hsp>
            <Hsp>
              <Hsp_bit-score>65.0</Hsp_bit-score>
              <Hsp_evalue>3.4e-10</Hsp_evalue>
              <Hsp_query-from>25</Hsp_query-from>
              <Hsp_query-to>40</Hsp_query-to>
              <Hsp_hit-from>45</Hsp_hit-from>
              <Hsp_hit-to>30</Hsp_hit-to>
              <Hsp_query-frame>1</Hsp_query-frame>
              <Hsp_hit-frame>-1</Hsp_hit-frame>
              <Hsp_identity>15</Hsp_identity>
              <Hsp_align-len>16</Hsp_align-len>
              <Hsp_qseq>TGCATGCATGCATGCA</Hsp_qseq>
              <Hsp_hseq>TGCATGCATGCATGCT</Hsp_hseq>
              <Hsp_midline>||||||||||||||| </Hsp_midline>
            </Hsp>
          </Hit_hsps>
        </Hit>
        <Hit>
          <Hit_id>gi|67890|ref|NM_002002.1|</Hit_id>
          <Hit_def>Mus musculus homolog mRNA</Hit_def>
          <Hit_accession>NM_002002</Hit_accession>
          <Hit_hsps>
            <Hsp>
              <Hsp_bit-score>80.0</Hsp_bit-score>
              <Hsp_evalue>2.0e-14</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>20</Hsp_query-to>
              <Hsp_hit-from>5</Hsp_hit-from>
              <Hsp_hit-to>24</Hsp_hit-to>
              <Hsp_query-frame>1</Hsp_query-frame>
              <Hsp_hit-frame>1</Hsp_hit-frame>
              <Hsp_identity>18</Hsp_identity>
              <Hsp_align-len>20</Hsp_align-len>
              <Hsp_qseq>ACGTACGTACGTACGTACGT</Hsp_qseq>
              <Hsp_hseq>ACGTACGTTCGTACGTACGA</Hsp_hseq>
              <Hsp_midline>|||||||| |||||||||| </Hsp_midline>
            </Hsp>
          </Hit_hsps>
        </Hit>
      </Iteration_hits>
    </Iteration>
  </BlastOutput_iterations>
</BlastOutput>
"""

SAMPLE_GB_1 = """LOCUS       NM_001001                 50 bp    mRNA    linear   PRI 01-JAN-2026
DEFINITION  Homo sapiens test gene mRNA.
ACCESSION   NM_001001
FEATURES             Location/Qualifiers
     CDS             5..40
                     /gene="TEST1"
                     /product="test protein 1"
ORIGIN
        1 aaaaaaaaaa acgtacgtac gtacgtacga tttttttttt cccccccccc
//
"""

SAMPLE_GB_2 = """LOCUS       NM_002002                 40 bp    mRNA    linear   ROD 01-JAN-2026
DEFINITION  Mus musculus homolog mRNA.
ACCESSION   NM_002002
FEATURES             Location/Qualifiers
     gene            1..35
                     /gene="Test2"
ORIGIN
        1 ggggacgtac gttcgtacgt acgatttttt aaaaaaaaaa
//
"""


class TestBlastAlignmentAndEFetchStep1(unittest.TestCase):
    def test_parse_hsp_details_matches_tabular_rows_and_preserves_alignment(self) -> None:
        _anns, rows = parse_blast_xml_hits(SAMPLE_BLAST_XML, max_evalue=1e-3)
        details = parse_blast_xml_hsp_details(SAMPLE_BLAST_XML, max_evalue=1e-3)
        self.assertEqual(len(details), len(rows))
        self.assertEqual(len(details), 3)

        h0 = details[0]
        self.assertEqual(h0.hit_accession, "NM_001001")
        self.assertEqual(h0.qseq, "ACGTACGTACGTACGTACGT")
        self.assertEqual(h0.hseq, "ACGTACGTACGTACGTACGA")
        self.assertEqual(h0.subject_start, 11)
        self.assertEqual(h0.subject_end, 30)
        self.assertEqual(h0.strand, "+")

        h1 = details[1]
        self.assertEqual(h1.strand, "-")
        self.assertEqual(h1.subject_start, 30)
        self.assertEqual(h1.subject_end, 45)

    def test_fetch_single_and_batch_subjects_preserve_native_and_blast_annotations(self) -> None:
        details = parse_blast_xml_hsp_details(SAMPLE_BLAST_XML, max_evalue=1e-3)
        calls: list[str] = []

        def mock_requester(url: str, _data: bytes | None, _timeout: float) -> str:
            calls.append(url)
            if "id=NM_001001" in url:
                return SAMPLE_GB_1
            if "id=NM_002002" in url:
                return SAMPLE_GB_2
            raise RuntimeError(f"Unexpected URL: {url}")

        # Single subject fetch
        rec1 = fetch_ncbi_subject_record(details[0], program="blastn", requester=mock_requester)
        self.assertEqual(rec1.name, "NM_001001")
        self.assertEqual(len(rec1.sequence_str), 50)
        blast_anns = [a for a in rec1.annotations if a.category == "BLAST Hit"]
        native_anns = [a for a in rec1.annotations if a.category != "BLAST Hit"]
        self.assertEqual(len(blast_anns), 1)
        self.assertGreaterEqual(len(native_anns), 1)
        self.assertEqual((blast_anns[0].start, blast_anns[0].end), (11, 30))

        # Batch fetch of all 3 HSPs across 2 unique accessions -> only 2 HTTP calls
        calls.clear()
        batch = fetch_ncbi_subject_records(details, program="blastn", requester=mock_requester)
        self.assertEqual(len(calls), 2)
        self.assertEqual(len(batch), 2)

        # NM_001001 should have both BLAST hit annotations (11..30 and 30..45)
        nm1_blast = [a for a in batch[0].annotations if a.category == "BLAST Hit"]
        self.assertEqual(len(nm1_blast), 2)
        self.assertEqual({(a.start, a.end) for a in nm1_blast}, {(11, 30), (30, 45)})

        # NM_002002 should have its native gene feature + 1 BLAST hit annotation (5..24)
        nm2_blast = [a for a in batch[1].annotations if a.category == "BLAST Hit"]
        self.assertEqual(len(nm2_blast), 1)
        self.assertEqual((nm2_blast[0].start, nm2_blast[0].end), (5, 24))


if __name__ == "__main__":
    unittest.main()
