"""Tests for v106 right-to-left selection, col-0 cursor, dual hbars, '*' strand, annotation shifting, blank startup, and examples."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

from pybioedit.controllers import AlignmentController, SequenceEditorController
from pybioedit.io import read_sequence_file
from pybioedit.models import ContigAssemblyConfig, SequenceAnnotation, SequenceRecord
from pybioedit.tools.contig_assembler import assemble_contigs


class TestFixesAnnotationsExamplesV106(unittest.TestCase):
    def test_right_to_left_extend_block_selection_excludes_anchor_right_base(self) -> None:
        rec = SequenceRecord.from_str("Seq1", "ACGTACGTAC")
        ctrl = AlignmentController(records=[rec])
        ctrl.cursor_row = 0
        ctrl.cursor_col = 5

        ctrl.extend_block_selection(0, -1)
        self.assertEqual(ctrl.block_selection, (0, 0, 4, 4))
        ctrl.extend_block_selection(0, -1)
        self.assertEqual(ctrl.block_selection, (0, 0, 3, 4))

        ctrl.extend_block_selection(0, 1)
        self.assertEqual(ctrl.block_selection, (0, 0, 4, 4))
        ctrl.extend_block_selection(0, 1)
        self.assertIsNone(ctrl.block_selection)

    def test_annotation_shifting_on_insert_extend_split_and_delete(self) -> None:
        rec = SequenceRecord.from_str("Test", "A" * 20)
        rec.annotations = [
            SequenceAnnotation(label="F1", start=5, end=10, category="CDS", strand="+"),
            SequenceAnnotation(label="F2", start=14, end=18, category="Misc", strand=None),
        ]
        ctrl = SequenceEditorController(rec)

        ctrl.cursor_pos = 2
        self.assertEqual(ctrl.annotations_spanning_insert_pos(2), [])
        ctrl.insert_text("GGG")
        self.assertEqual((ctrl.record.annotations[0].start, ctrl.record.annotations[0].end), (8, 13))
        self.assertEqual((ctrl.record.annotations[1].start, ctrl.record.annotations[1].end), (17, 21))

        self.assertEqual(ctrl.annotations_spanning_insert_pos(10), [0])
        ctrl.cursor_pos = 10
        ctrl.insert_text("TTTT", interior_feature_mode="extend")
        self.assertEqual((ctrl.record.annotations[0].start, ctrl.record.annotations[0].end), (8, 17))
        self.assertEqual((ctrl.record.annotations[1].start, ctrl.record.annotations[1].end), (21, 25))

        ctrl.undo()
        self.assertEqual((ctrl.record.annotations[0].start, ctrl.record.annotations[0].end), (8, 13))

        ctrl.cursor_pos = 10
        ctrl.insert_text("CCCC", interior_feature_mode="split")
        self.assertEqual(len(ctrl.record.annotations), 3)
        f1_left, f1_right, f2 = ctrl.record.annotations
        self.assertEqual(f1_left.label, "F1")
        self.assertEqual(f1_right.label, "F1")
        self.assertEqual((f1_left.start, f1_left.end), (8, 10))
        self.assertEqual((f1_right.start, f1_right.end), (15, 17))
        self.assertEqual((f2.start, f2.end), (21, 25))

        ctrl.selection = (21, 22)
        ctrl.delete_selection_or_char()
        self.assertEqual((ctrl.record.annotations[2].start, ctrl.record.annotations[2].end), (21, 23))

        ctrl.selection = (0, 1)
        ctrl.delete_selection_or_char()
        self.assertEqual((ctrl.record.annotations[0].start, ctrl.record.annotations[0].end), (6, 8))
        self.assertEqual((ctrl.record.annotations[1].start, ctrl.record.annotations[1].end), (13, 15))
        self.assertEqual((ctrl.record.annotations[2].start, ctrl.record.annotations[2].end), (19, 21))

    def test_source_wiring_for_dual_hbars_cursor_strand_star_blank_startup_and_no_demo_trace(self) -> None:
        root = Path(__file__).resolve().parents[1]
        ac_src = (root / "src" / "pybioedit" / "ui_qt" / "alignment_canvas.py").read_text(encoding="utf-8")
        self.assertIn("self.name_hbar = QScrollBar", ac_src)
        self.assertIn("self.seq_hbar = QScrollBar", ac_src)
        self.assertIn("def _position_hbars", ac_src)
        self.assertIn("cx = int(x0) + (2 if c_idx == scroll_x else 0)", ac_src)

        ann_src = (root / "src" / "pybioedit" / "ui_qt" / "annotation_dialog.py").read_text(encoding="utf-8")
        self.assertIn('self.strand_cb.addItems(["+", "-", "*"])', ann_src)
        se_src = (root / "src" / "pybioedit" / "ui_qt" / "seq_editor_window.py").read_text(encoding="utf-8")
        self.assertIn("def insert_text_with_feature_prompt", se_src)

        mw_src = (root / "src" / "pybioedit" / "ui_qt" / "main_window.py").read_text(encoding="utf-8")
        self.assertNotIn("Open Demo Sanger Trace", mw_src)
        self.assertIn("records=list(records) if records is not None else []", mw_src)

    def test_examples_folder_files_parse_and_assemble(self) -> None:
        ex_dir = Path(__file__).resolve().parents[1] / "examples"
        self.assertTrue(ex_dir.is_dir())

        dna_recs = read_sequence_file(ex_dir / "dna_alignment_example.fasta")
        self.assertEqual(len(dna_recs), 5)

        prot_recs = read_sequence_file(ex_dir / "protein_alignment_example.fasta")
        self.assertEqual(len(prot_recs), 5)

        reads = read_sequence_file(ex_dir / "contig_assembly_reads.fasta")
        self.assertGreaterEqual(len(reads), 5)
        asm = assemble_contigs(reads, ContigAssemblyConfig(min_overlap=40, min_identity=0.95))
        self.assertEqual(len(asm.contigs), 1)
        self.assertGreaterEqual(len(asm.contigs[0].consensus_record.seq), 1000)

        puc = read_sequence_file(ex_dir / "pUC18.gb")
        self.assertEqual(len(puc), 1)
        self.assertEqual(puc[0].ungapped_length, 2686)
        self.assertEqual(puc[0].topology, "circular")
        self.assertGreaterEqual(len(puc[0].annotations), 5)
        labels = {a.label for a in puc[0].annotations}
        self.assertIn("AmpR", labels)
        self.assertIn("MCS", labels)

    def test_live_qt_blank_startup_dual_hbars_and_unstranded_feature_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.main_window import QtMainWindow
        from pybioedit.ui_qt.seq_editor_window import QtAnnotationDialog

        app = QApplication.instance() or QApplication([])
        mw = QtMainWindow()
        self.assertEqual(len(mw.controller.records), 0)
        self.assertIs(mw.canvas.horizontalScrollBar(), mw.canvas.seq_hbar)
        self.assertIsNotNone(mw.canvas.name_hbar)
        mw.close()

        dlg = QtAnnotationDialog(100, default_start=10, default_end=20)
        dlg.strand_cb.setCurrentText("*")
        dlg._on_ok()
        self.assertIsNotNone(dlg.result_annotation)
        self.assertIsNone(dlg.result_annotation.strand)
        self.assertIsNotNone(app)


    def test_compute_consensus_tiled_contig_coverage_and_dots_mode_source(self) -> None:
        from pybioedit.models.analysis import compute_consensus

        # Simulate a tiled contig alignment (5 reads + 1 consensus, low per-column coverage)
        recs = [
            SequenceRecord.from_str("Consensus", "ACGTACGTAC"),
            SequenceRecord.from_str("Read1",     "ACGT------"),
            SequenceRecord.from_str("Read2",     "--GTAC----"),
            SequenceRecord.from_str("Read3",     "----ACGT--"),
            SequenceRecord.from_str("Read4",     "------GTAC"),
            SequenceRecord.from_str("Read5",     "-------TAC"),
        ]
        cons, freqs = compute_consensus(recs)
        self.assertEqual(cons, "ACGTACGTAC")
        # Every column has 100% agreement among non-gap bases covering that column
        for f in freqs:
            self.assertAlmostEqual(f, 1.0)

        # Verify QtAlignmentCanvas decouples Dots match from threshold gating
        root = Path(__file__).resolve().parents[1]
        ac_src = (root / "src" / "pybioedit" / "ui_qt" / "alignment_canvas.py").read_text(encoding="utf-8")
        self.assertIn("is_dot_match = matches_cons", ac_src)
        self.assertIn("if is_dot_match:", ac_src)

    def test_annotation_save_defaults_and_warning_wiring_v109(self) -> None:
        from pybioedit.io import ANNOTATION_CAPABLE_FORMATS, format_supports_annotations

        self.assertIn("genbank", ANNOTATION_CAPABLE_FORMATS)
        self.assertTrue(format_supports_annotations("genbank"))
        self.assertTrue(format_supports_annotations("plasmid.gb"))
        self.assertTrue(format_supports_annotations("plasmid.dna"))
        self.assertTrue(format_supports_annotations("seq.embl"))
        self.assertFalse(format_supports_annotations("fasta"))
        self.assertFalse(format_supports_annotations("seqs.fasta"))
        self.assertFalse(format_supports_annotations("aln.aln"))

        root = Path(__file__).resolve().parents[1]
        mw_src = (root / "src" / "pybioedit" / "ui_qt" / "main_window.py").read_text(encoding="utf-8")
        self.assertIn("def build_save_as_defaults", mw_src)
        self.assertIn("def _confirm_save_path", mw_src)
        self.assertIn("Annotations Will Be Lost", mw_src)
        self.assertIn("if not format_supports_annotations(fmt):", mw_src)

        if importlib.util.find_spec("PySide6") is not None:
            from pybioedit.ui_qt.main_window import QtMainWindow

            plain = [SequenceRecord.from_str("Seq1", "ACGTACGT")]
            ann_rec = SequenceRecord.from_str("pTest", "ACGTACGT")
            ann_rec.annotations.append(SequenceAnnotation(label="ORF1", start=1, end=6))

            # Unannotated clipboard sequence -> FASTA default
            p, _f, sf = QtMainWindow.build_save_as_defaults(None, plain)
            self.assertTrue(p.endswith(".fasta"))
            self.assertIn("FASTA", sf)

            # Annotated clipboard sequence -> GenBank (.gb) default
            p, _f, sf = QtMainWindow.build_save_as_defaults(None, [ann_rec])
            self.assertEqual(p, "pTest.gb")
            self.assertIn("GenBank", sf)

            # Annotated sequence loaded from .fasta -> Save As defaults to .gb
            p, _f, sf = QtMainWindow.build_save_as_defaults("/tmp/my_seq.fasta", [ann_rec])
            self.assertEqual(Path(p), Path("/tmp/my_seq.gb"))
            self.assertIn("GenBank", sf)

            # Annotated sequence already in .gb -> preserves .gb
            p, _f, sf = QtMainWindow.build_save_as_defaults("/tmp/my_seq.gb", [ann_rec])
            self.assertEqual(Path(p), Path("/tmp/my_seq.gb"))
            self.assertIn("GenBank", sf)

if __name__ == "__main__":
    unittest.main()
