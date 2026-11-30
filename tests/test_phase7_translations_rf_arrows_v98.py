"""Tests for v98 multi-CDS SnapGene translation contrast, +1/+2/+3 RF checkboxes, and directional feature arrows."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

from pybioedit.io.sequence_export import (
    SequenceGraphicOptions,
    _readable_on_white_hex,
    render_annotated_sequence_svg,
)
from pybioedit.models import SequenceAnnotation, SequenceRecord, compute_annotated_translations


class TestTranslationsRfArrowsV98(unittest.TestCase):
    def test_multi_cds_including_reverse_snapgene_ampr_and_pastel_contrast(self) -> None:
        seq = ("ATG" + "GCC" * 10 + "TAA") + ("A" * 20) + ("TTA" + "GGC" * 10 + "CAT")
        rec = SequenceRecord.from_str("pSnapTest", seq, topology="circular")
        rec.annotations.append(
            SequenceAnnotation(
                label="CDS1", name="CDS1", start=1, end=36, category="CDS", strand="+", color="#1565c0"
            )
        )
        rec.annotations.append(
            SequenceAnnotation(
                label="AmpR",
                name="AmpR",
                start=57,
                end=92,
                category="CDS",
                strand="-",
                color="#ccffcc",
                segments=[(57, 74), (75, 92)],
                qualifiers={"codon_start": ["1"]},
            )
        )
        tracks = compute_annotated_translations(rec)
        self.assertEqual(len(tracks), 2)
        self.assertEqual({t.label for t in tracks}, {"CDS1", "AmpR"})

        darkened = _readable_on_white_hex("#ccffcc")
        self.assertNotEqual(darkened.lower(), "#ccffcc")

        svg = render_annotated_sequence_svg(
            rec,
            options=SequenceGraphicOptions(show_annotated_translations=True),
        )
        self.assertIn("CDS1", svg)
        self.assertIn("AmpR", svg)
        self.assertIn(darkened, svg)

    def test_seq_editor_has_rf_checkboxes_and_directional_arrow_polygons(self) -> None:
        se_path = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt" / "seq_editor_window.py"
        src = se_path.read_text(encoding="utf-8")
        self.assertIn("self.rf_checkboxes", src)
        self.assertIn("self.rev_rf_checkboxes", src)
        self.assertIn("def set_rev_reading_frame_enabled", src)
        self.assertIn("self.frames_toolbar", src)
        self.assertIn("self.show_frames_act", src)
        self.assertIn('menu.addMenu("Show Frames")', src)
        self.assertIn("def set_reading_frame_enabled", src)
        self.assertIn("painter.drawPolygon(poly)", src)
        self.assertIn("pt_right = ann.strand ==", src)
        self.assertIn("pt_left = ann.strand ==", src)

    def test_live_rf_checkboxes_and_arrows_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.seq_editor_window import QtSequenceEditorWindow

        app = QApplication.instance() or QApplication([])
        rec = SequenceRecord.from_str("Seq1", "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG")
        rec.annotations.append(
            SequenceAnnotation(label="Fwd", name="Fwd", start=1, end=15, category="CDS", strand="+", color="#1565c0")
        )
        rec.annotations.append(
            SequenceAnnotation(label="Rev", name="Rev", start=19, end=36, category="CDS", strand="-", color="#ccffcc")
        )
        win = QtSequenceEditorWindow(rec)
        self.assertTrue(win.frames_toolbar.isHidden())
        win.show_frames_act.setChecked(True)
        self.assertFalse(win.frames_toolbar.isHidden())
        ctx_menu = win._build_context_menu(None, 0)
        submenus = [a.text() for a in ctx_menu.actions() if a.menu() is not None]
        self.assertIn("Show Frames", submenus)
        self.assertEqual(set(win.rf_checkboxes.keys()), {0, 1, 2})
        win.rf_checkboxes[1].setChecked(True)
        self.assertEqual(win.canvas.active_reading_frames, {1})
        win.rf_checkboxes[2].setChecked(True)
        self.assertEqual(win.canvas.active_reading_frames, {1, 2})
        self.assertEqual(set(win.rev_rf_checkboxes.keys()), {0, 1, 2})
        win.rev_rf_checkboxes[0].setChecked(True)
        self.assertEqual(win.canvas.active_rev_reading_frames, {0})
        win.show_ann_trans_chk.setChecked(True)
        win.canvas.repaint()
        win.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
