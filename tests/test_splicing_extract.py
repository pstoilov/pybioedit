"""Tests for standalone Transcript & Exon Extraction (models/splicing.py + UI dialog)."""

from __future__ import annotations

import unittest
from unittest.mock import patch

from pybioedit.config.keybindings import ACTION_GROUPS, ACTION_LABELS, DEFAULT_KEYBINDINGS, detect_shortcut_conflicts
from pybioedit.models import (
    SequenceAnnotation,
    SequenceRecord,
    extract_spliced_isoforms,
    extract_transcript_exons,
    list_spliced_transcripts,
    reverse_complement,
)


def _make_dual_strand_genomic_record() -> SequenceRecord:
    """Create a genomic locus with one '+' strand transcript (3 exons) and one '-' strand transcript (2 exons)."""
    # Plus-strand exons:
    p_ex1 = "ATGGCCATTGTAATG"       # 1..15 (15 bp)
    p_in1 = "A" * 30                # 16..45
    p_ex2 = "GGGCCGCTGAAAGGG"       # 46..60 (15 bp)
    p_in2 = "C" * 30                # 61..90
    p_ex3 = "TGCCCGATAG"            # 91..100 (10 bp)
    spacer = "T" * 20               # 101..120
    # Minus-strand gene (sense exon1 = 5'-most is at HIGH genomic coords; exon2 = 3'-most at LOW coords):
    m_ex2_sense = "CCCTAAGGGTTT"    # 12 bp (3'-most exon)
    m_ex1_sense = "ATGAAACCCGGGTTT" # 15 bp (5'-most exon, starts with ATG)
    m_ex2_genomic = reverse_complement(m_ex2_sense)  # 121..132
    m_in1 = "G" * 25                                 # 133..157
    m_ex1_genomic = reverse_complement(m_ex1_sense)  # 158..172

    full_seq = p_ex1 + p_in1 + p_ex2 + p_in2 + p_ex3 + spacer + m_ex2_genomic + m_in1 + m_ex1_genomic
    return SequenceRecord.from_str(
        "Locus_AB",
        full_seq,
        annotations=[
            SequenceAnnotation(
                label="GeneA",
                name="GeneA_mRNA",
                start=1,
                end=100,
                strand="+",
                category="mRNA",
                segments=[(1, 15), (46, 60), (91, 100)],
                qualifiers={"transcript_id": ["NM_0001.1"]},
            ),
            SequenceAnnotation(
                label="GeneB",
                name="GeneB_CDS",
                start=121,
                end=172,
                strand="-",
                category="CDS",
                segments=[(121, 132), (158, 172)],
                qualifiers={"transcript_id": ["NM_0002.1"]},
            ),
        ],
    )


class TestSplicingExtractionEngine(unittest.TestCase):
    def test_keybindings_registered_without_conflicts(self) -> None:
        grouped = {aid for _, ids in ACTION_GROUPS for aid in ids}
        for aid in ("seq.extract_transcripts", "seq.extract_exons"):
            self.assertIn(aid, ACTION_LABELS)
            self.assertIn(aid, grouped)
        self.assertEqual(detect_shortcut_conflicts(DEFAULT_KEYBINDINGS), {})

    def test_extract_transcripts_sense_orientation_and_exon_annotations(self) -> None:
        rec = _make_dual_strand_genomic_record()
        specs = list_spliced_transcripts(rec)
        self.assertEqual(len(specs), 2)

        # Plus-strand transcript
        sp_a = specs[0]
        self.assertEqual(sp_a.transcript_id, "NM_0001.1")
        self.assertEqual(sp_a.strand, "+")
        self.assertEqual(sp_a.exon_count, 3)
        self.assertEqual(sp_a.sequence, "ATGGCCATTGTAATGGGGCCGCTGAAAGGGTGCCCGATAG")
        self.assertEqual([a.label for a in sp_a.record.annotations], ["Exon 1", "Exon 2", "Exon 3"])
        self.assertEqual([(a.start, a.end, a.strand) for a in sp_a.record.annotations], [(1, 15, "+"), (16, 30, "+"), (31, 40, "+")])

        # Minus-strand transcript is reverse-complemented into 5'->3' sense orientation
        sp_b = specs[1]
        self.assertEqual(sp_b.transcript_id, "NM_0002.1")
        self.assertEqual(sp_b.strand, "-")
        self.assertEqual(sp_b.exon_count, 2)
        self.assertEqual(sp_b.sequence, "ATGAAACCCGGGTTTCCCTAAGGGTTT")
        # Genomic exons ordered 5'->3' (descending genomic coordinates for '-' strand!)
        self.assertEqual(sp_b.genomic_exons, ((158, 172), (121, 132)))
        self.assertEqual([(a.start, a.end, a.strand) for a in sp_b.record.annotations], [(1, 15, "+"), (16, 27, "+")])

        # Selected subset extraction
        only_b = extract_spliced_isoforms(rec, selected_indices=[1])
        self.assertEqual(len(only_b), 1)
        self.assertEqual(only_b[0].ungapped_sequence_str, "ATGAAACCCGGGTTTCCCTAAGGGTTT")

    def test_extract_exons_sense_orientation_numbering_and_metadata(self) -> None:
        rec = _make_dual_strand_genomic_record()
        exons = extract_transcript_exons(rec)
        self.assertEqual(len(exons), 5)  # 3 from GeneA + 2 from GeneB

        # GeneA exons (plus strand)
        self.assertEqual([e.name for e in exons[:3]], ["NM_0001.1_Exon1", "NM_0001.1_Exon2", "NM_0001.1_Exon3"])
        self.assertEqual(exons[0].ungapped_sequence_str, "ATGGCCATTGTAATG")
        self.assertEqual(exons[1].ungapped_sequence_str, "GGGCCGCTGAAAGGG")
        self.assertEqual(exons[2].ungapped_sequence_str, "TGCCCGATAG")

        # GeneB exons (minus strand -> reversed order AND reverse-complemented to sense!)
        self.assertEqual([e.name for e in exons[3:]], ["NM_0002.1_Exon1", "NM_0002.1_Exon2"])
        self.assertEqual(exons[3].ungapped_sequence_str, "ATGAAACCCGGGTTT")
        self.assertEqual(exons[4].ungapped_sequence_str, "CCCTAAGGGTTT")

        for ex in exons[3:]:
            self.assertEqual(len(ex.annotations), 1)
            ann = ex.annotations[0]
            self.assertEqual(ann.category, "Exon")
            self.assertEqual(ann.strand, "+")
            self.assertEqual(ann.qualifiers.get("transcript_id"), ["NM_0002.1"])
            self.assertEqual(ann.qualifiers.get("genomic_strand"), ["-"])
        self.assertEqual(exons[3].annotations[0].qualifiers.get("exon_number"), ["1"])
        self.assertEqual(exons[4].annotations[0].qualifiers.get("exon_number"), ["2"])

        # Selected transcript only
        only_b_exons = extract_transcript_exons(rec, selected_indices=[1])
        self.assertEqual([e.name for e in only_b_exons], ["NM_0002.1_Exon1", "NM_0002.1_Exon2"])


class TestSplicingExtractionDialog(unittest.TestCase):
    def test_dialog_selection_and_missing_annotation_notice(self) -> None:
        try:
            from PySide6.QtCore import Qt
            from PySide6.QtWidgets import QApplication, QMessageBox
            from pybioedit.ui_qt.transcript_extract_dialog import (
                QtTranscriptExtractDialog,
                prompt_and_extract_transcripts_or_exons,
            )
        except Exception as exc:
            self.skipTest(f"PySide6 unavailable: {exc}")

        app = QApplication.instance() or QApplication([])
        self.assertIsNotNone(app)

        # Unannotated sequence pops notice and returns None
        plain = SequenceRecord.from_str("PlainSeq", "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG")
        with patch.object(QMessageBox, "information") as mock_info:
            res = prompt_and_extract_transcripts_or_exons(plain, mode="transcripts")
            self.assertIsNone(res)
            self.assertEqual(mock_info.call_count, 1)

        # Annotated sequence: test dialog selecting only the minus-strand transcript for exon extraction
        rec = _make_dual_strand_genomic_record()
        specs = list_spliced_transcripts(rec)
        dlg = QtTranscriptExtractDialog(rec, specs, mode="exons", allow_append_current=True)
        try:
            self.assertEqual(dlg.selected_indices(), [0, 1])
            dlg.table.item(0, 0).setCheckState(Qt.CheckState.Unchecked)
            dlg.rb_append.setChecked(True)
            dlg._accept_selection()
            self.assertEqual(dlg.result_target, "append")
            self.assertEqual([r.name for r in dlg.result_records], ["NM_0002.1_Exon1", "NM_0002.1_Exon2"])
        finally:
            dlg.close()


if __name__ == "__main__":
    unittest.main()
