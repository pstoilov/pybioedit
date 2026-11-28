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


    def test_indel_insertion_and_deletion_assembly(self) -> None:
        template = (
            "ATGCGATCGATCGTAGCTAGCTAGCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCGATCGA"
            "TGCTAGCTAGCATCGATCGATCGATGCTAG"
        )
        # Read 1: prefix (0..62)
        r1 = SequenceRecord.from_str("Read_Fwd1", template[:62])
        # Read 2: suffix (20..end) with a 2-bp deletion at index 35..37
        r2_seq = template[20:35] + template[37:]
        r2 = SequenceRecord.from_str("Read_Del", r2_seq)
        # Read 3: middle (10..78) with a 1-bp insertion ('A') at index 45
        r3_seq = template[10:45] + "A" + template[45:78]
        r3 = SequenceRecord.from_str("Read_Ins", r3_seq)

        res = assemble_contigs(
            [r1, r2, r3],
            ContigAssemblyConfig(min_overlap=20, min_identity=0.85, consensus_threshold=0.6),
        )
        self.assertEqual(len(res.contigs), 1)
        contig = res.contigs[0]
        self.assertEqual(contig.num_reads, 3)
        assert contig.consensus_record is not None
        # All aligned rows (including consensus) must have identical length
        aln_recs = contig.to_alignment_records(include_consensus=True)
        self.assertEqual(len({len(r.sequence_str) for r in aln_recs}), 1)
        # Ungapped consensus should recover the true template (majority vote resolves both indels)
        self.assertEqual(contig.consensus_record.ungapped_sequence_str, template)

    def test_reverse_complement_read_with_indel_and_containment(self) -> None:
        template = (
            "GCTAGCTACGATCGATCGTAGCTAGCATCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCTA"
            "CGATCGATGCTAGCTAGCATCGATCGTAGC"
        )
        r_long = SequenceRecord.from_str("Long_Fwd", template)
        # Contained reverse-complement read with a 1-bp deletion in the middle
        inner = template[15:40] + template[41:75]
        r_rc_del = SequenceRecord.from_str("Inner_RevDel", _revcomp(inner))

        res = assemble_contigs(
            [r_long, r_rc_del],
            ContigAssemblyConfig(min_overlap=20, min_identity=0.85, allow_reverse_complement=True),
        )
        self.assertEqual(len(res.contigs), 1)
        contig = res.contigs[0]
        self.assertEqual(contig.num_reads, 2)
        self.assertIn("Inner_RevDel-", contig.revcomp_reads)
        # Verify internal gap was introduced in the shorter read
        rev_rec = [r for r in contig.read_records if r.name == "Inner_RevDel-"][0]
        trimmed_rev = rev_rec.sequence_str.strip("-")
        self.assertIn("-", trimmed_rev)

if __name__ == "__main__":
    unittest.main()
