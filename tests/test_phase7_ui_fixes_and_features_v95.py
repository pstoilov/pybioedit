"""Tests for v95 Windows dark menu styling, shortcuts, Find, Select-to-Beginning/End, Plasmid Zoom, and Translations."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

from pybioedit.config.keybindings import DEFAULT_KEYBINDINGS, tk_shortcut_to_portable
from pybioedit.controllers.alignment_controller import AlignmentController
from pybioedit.io.sequence_export import SequenceGraphicOptions, render_annotated_sequence_svg
from pybioedit.models import SequenceAnnotation, SequenceRecord, compute_annotated_translations


class TestUiFixesAndFeaturesV95(unittest.TestCase):
    def test_windows_dark_menu_qss_and_fusion_style_present(self) -> None:
        icons_path = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt" / "icons.py"
        src = icons_path.read_text(encoding="utf-8")
        self.assertIn('app.setStyle("Fusion")', src)
        self.assertIn("QMenuBar::item", src)
        self.assertIn("QMenu::item", src)
        self.assertIn("app.setStyleSheet(dark_qss)", src)

    def test_requested_default_keybindings(self) -> None:
        expected = {
            "edit.find": "Ctrl+F",
            "seq.revcomp_selected": "Ctrl+R",
            "edit.copy_sequences": "Ctrl+Shift+C",
            "edit.cut_sequences": "Ctrl+Shift+X",
            "edit.paste_sequences": "Ctrl+Shift+V",
            "seq.toggle_translation": "Ctrl+G",
            "seq.reverse_selected": "Ctrl+Shift+R",
        }
        for act_id, chord in expected.items():
            self.assertIn(act_id, DEFAULT_KEYBINDINGS)
            self.assertEqual(tk_shortcut_to_portable(DEFAULT_KEYBINDINGS[act_id]), chord)

    def test_alignment_controller_find_motif_gap_tolerant_and_wrapping(self) -> None:
        recs = [
            SequenceRecord.from_str("Seq1", "AA-TG--CGATCG"),
            SequenceRecord.from_str("Seq2", "TTTTGAATTCCCC"),
        ]
        ctrl = AlignmentController(records=recs)
        ctrl.cursor_row = 0
        ctrl.cursor_col = 0
        # Gap-tolerant match for ATGCG in Seq1 (spans cols 1..7)
        hit1 = ctrl.find_motif("ATGCG", start_row=0, start_col=0)
        self.assertEqual(hit1, (0, 1, 8))
        self.assertEqual(ctrl.block_selection, (0, 0, 1, 8))

        # Match in Seq2 for GAATTC
        hit2 = ctrl.find_motif("GAATTC")
        self.assertEqual(hit2, (1, 4, 9))

        # Wrap back to Seq1
        hit3 = ctrl.find_motif("ATGCG")
        self.assertEqual(hit3, (0, 1, 8))

    def test_compute_annotated_translations_forward_reverse_and_spliced(self) -> None:
        # Forward CDS: ATG (M), GCC (A), TAA (*) at 1..9
        # Reverse ORF: 13..21 = TTA (revcomp TAA=*), GGC (revcomp GCC=A), CAT (revcomp ATG=M)
        seq = "ATGGCCTAA" + "NNN" + "TTAGGCCAT"
        rec = SequenceRecord.from_str("TestSeq", seq)
        rec.annotations.append(
            SequenceAnnotation(label="FwdCDS", name="FwdCDS", start=1, end=9, strand="+", category="CDS")
        )
        rec.annotations.append(
            SequenceAnnotation(label="RevORF", name="RevORF", start=13, end=21, strand="-", category="ORF")
        )
        rec.annotations.append(
            SequenceAnnotation(label="Prom", name="Prom", start=1, end=6, strand="+", category="Promoter")
        )
        tracks = compute_annotated_translations(rec)
        self.assertEqual(len(tracks), 2)

        fwd = [t for t in tracks if t.label == "FwdCDS"][0]
        self.assertEqual(fwd.aa_by_pos, {1: "M", 4: "A", 7: "*"})

        rev = [t for t in tracks if t.label == "RevORF"][0]
        # Reverse strand reads 21..13: CAT->ATG (M at pos 19), GGC->GCC (A at pos 16), TTA->TAA (* at pos 13)
        self.assertEqual(rev.aa_by_pos, {19: "M", 16: "A", 13: "*"})

        # Graphic export includes translated amino acids when show_annotated_translations=True
        svg = render_annotated_sequence_svg(
            rec,
            options=SequenceGraphicOptions(show_annotated_translations=True),
        )
        self.assertIn("FwdCDS", svg)
        self.assertIn(">M<", svg)

    def test_select_to_beginning_end_plasmid_zoom_and_translation_controls_source(self) -> None:
        qt_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt"
        for fname in ("alignment_canvas.py", "seq_editor_window.py", "primer3_dialog.py"):
            src = (qt_dir / fname).read_text(encoding="utf-8")
            self.assertIn("def select_to_beginning", src, f"{fname} missing select_to_beginning")
            self.assertIn("def select_to_end", src, f"{fname} missing select_to_end")
            self.assertIn("Key_Home", src, f"{fname} missing Ctrl+Home handler")
            self.assertIn("Key_End", src, f"{fname} missing Ctrl+End handler")

        pm_src = (qt_dir / "plasmid_map_window.py").read_text(encoding="utf-8")
        self.assertIn("QScrollArea", pm_src)
        self.assertIn("def set_zoom", pm_src)
        self.assertIn("def wheelEvent", pm_src)

        se_src = (qt_dir / "seq_editor_window.py").read_text(encoding="utf-8")
        self.assertIn("self.rf_checkboxes", se_src)
        self.assertIn("self.show_ann_trans_chk", se_src)

        sp_src = (qt_dir / "sequence_print_window.py").read_text(encoding="utf-8")
        self.assertIn("self.ann_trans_chk", sp_src)
        self.assertIn("show_annotated_translations=", sp_src)

    def test_live_qt_v95_features_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.main_window import QtMainWindow
        from pybioedit.ui_qt.plasmid_map_window import QtPlasmidMapWindow
        from pybioedit.ui_qt.primer3_dialog import QtPrimer3Dialog
        from pybioedit.ui_qt.seq_editor_window import QtSequenceEditorWindow
        from pybioedit.ui_qt.sequence_print_window import QtSequencePrintExportWindow

        app = QApplication.instance() or QApplication([])
        rec = SequenceRecord.from_str("Seq1", "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG")
        rec.annotations.append(
            SequenceAnnotation(label="CDS1", name="CDS1", start=1, end=21, strand="+", category="CDS")
        )

        # Main window: Find & Select to Beginning / End
        mw = QtMainWindow(records=[rec])
        hit = mw.find_motif("GCCATT")
        self.assertEqual(hit, (0, 3, 8))
        mw.canvas.select_to_end()
        self.assertEqual(mw.controller.cursor_col, len(rec.seq) - 1)
        mw.canvas.select_to_beginning()
        self.assertEqual(mw.controller.cursor_col, 0)

        # Seq editor: 1/2/3 reading frames + annotated CDS translation + Select to Beginning/End
        se = QtSequenceEditorWindow(rec)
        se.canvas.set_translation_frames(3)
        se.canvas.set_show_annotated_translations(True)
        se.canvas.repaint()
        se.controller.cursor_pos = 10
        se.canvas.select_to_beginning()
        self.assertEqual(se.controller.selection, (0, 10))
        se.controller.cursor_pos = 10
        se.canvas.select_to_end()
        self.assertEqual(se.controller.selection, (10, len(rec.seq) - 1))

        # Primer3: Select to Beginning/End
        p3 = QtPrimer3Dialog([rec])
        p3.main_tab.selector._cursor_idx = 12
        p3.main_tab.selector.select_to_beginning()
        self.assertEqual(p3.main_tab.selector.get_selected_1based_range(), (1, 13))
        p3.main_tab.selector._cursor_idx = 12
        p3.main_tab.selector.select_to_end()
        self.assertEqual(p3.main_tab.selector.get_selected_1based_range(), (13, len(rec.seq)))

        # Plasmid map: Zoom & scroll
        pm = QtPlasmidMapWindow(rec)
        pm.set_zoom(2.0)
        self.assertEqual(pm.canvas.zoom_factor, 2.0)
        self.assertGreater(pm.canvas.width(), 1000)

        # Print window: Translate CDS/ORF toggle
        pr = QtSequencePrintExportWindow(rec)
        pr.ann_trans_chk.setChecked(True)
        self.assertTrue(pr.build_graphic_options().show_annotated_translations)

        for w in (mw, se, p3, pm, pr):
            w.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
