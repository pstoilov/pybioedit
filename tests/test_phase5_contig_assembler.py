"""Unit tests for Step 1: OLC contig assembly models, overlap detection, and consensus."""

from __future__ import annotations

import unittest

from pybioedit.models import ContigAssemblyConfig, SequenceRecord
from pybioedit.tools import assemble_contigs, find_best_overlap


def _revcomp(seq: str) -> str:
    tbl = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(tbl)[::-1]


class TestContigAssemblerStep1(unittest.TestCase):
    def test_find_best_overlap_and_assemble_overlapping_reads(self) -> None:
        shared = "ATGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
        r1 = SequenceRecord.from_str("Read1_Fwd", "CCCC" + shared)
        r2 = SequenceRecord.from_str("Read2_Mid", shared + "GGGG")
        r3 = SequenceRecord.from_str("Unrelated", "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT")

        hit = find_best_overlap(r1.sequence_str, r2.sequence_str, min_overlap=20, min_identity=0.9)
        self.assertIsNotNone(hit)
        assert hit is not None
        self.assertEqual(hit[0], 4)

        res = assemble_contigs(
            [r1, r2, r3],
            ContigAssemblyConfig(min_overlap=20, min_identity=0.9, consensus_threshold=0.5),
        )
        self.assertEqual(len(res.contigs), 1)
        contig = res.contigs[0]
        self.assertEqual(contig.num_reads, 2)
        self.assertIsNotNone(contig.consensus_record)
        assert contig.consensus_record is not None
        self.assertEqual(contig.consensus_record.sequence_str.replace("-", ""), "CCCC" + shared + "GGGG")

        aln_recs = contig.to_alignment_records(include_consensus=True)
        self.assertEqual(len(aln_recs), 3)
        self.assertEqual({len(a.sequence_str) for a in aln_recs}, {len(aln_recs[0].sequence_str)})
        self.assertEqual(len(res.singleton_records), 1)
        self.assertEqual(res.singleton_records[0].name, "Unrelated")

    def test_reverse_complement_read_assembly(self) -> None:
        # Distinct non-repeating bases at every position so suffix-prefix offset is unambiguous
        bases_cycle = "ACGTACGTATGCGATCGATCGTTAGCTAGCTAGGCTAGCTACGATCGATCGTAGCTAGCTAGCATCGATCGATGCTAGCTAGCATCGATCGTAGCTAG"
        full_target = bases_cycle[:80]
        fwd_read = SequenceRecord.from_str("Read_Plus", full_target[:55])
        rev_read = SequenceRecord.from_str("Read_Minus", _revcomp(full_target[25:]))

        res = assemble_contigs(
            [fwd_read, rev_read],
            ContigAssemblyConfig(min_overlap=20, min_identity=0.9, allow_reverse_complement=True),
        )
        self.assertEqual(len(res.contigs), 1)
        assert res.contigs[0].consensus_record is not None
        self.assertEqual(res.contigs[0].consensus_record.sequence_str, full_target)


if __name__ == "__main__":
    unittest.main()
