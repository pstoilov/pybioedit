"""Tests for v83 sequence feature tracks in Qt Primer3 Main tab canvas."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest


class TestQtPrimer3FeaturesV83(unittest.TestCase):
    def test_primer3_selector_renders_annotations_and_supports_feature_dblclick(self) -> None:
        p3_path = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt" / "primer3_dialog.py"
        src = p3_path.read_text(encoding="utf-8")
        self.assertIn("_pack_line_annotations", src)
        tree = ast.parse(src, filename="primer3_dialog.py")
        methods = {n.name for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}
        self.assertIn("_hit_test_annotation", methods)
        self.assertIn("mouseDoubleClickEvent", methods)

    def test_primer3_main_tab_instantiates_with_annotated_record_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.models import SequenceAnnotation, SequenceRecord
        from pybioedit.tools.primer3_config import Primer3Config
        from pybioedit.ui_qt.primer3_dialog import QtPrimer3MainTab

        app = QApplication.instance() or QApplication([])
        rec = SequenceRecord.from_str("Seq1", "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG")
        rec.annotations.append(
            SequenceAnnotation(label="Exon1", name="Exon1", start=1, end=18, category="Exon")
        )
        tab = QtPrimer3MainTab(rec, Primer3Config())
        tab.resize(700, 400)
        tab.seq_canvas.repaint()
        self.assertEqual(len(tab.seq_canvas.record.annotations), 1)
        tab.close()
        self.assertIsNotNone(app)

    def test_primer3_last_row_stacked_annotations_and_target_flanking_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.models import SequenceAnnotation, SequenceRecord
        from pybioedit.tools.primer3_config import Primer3Config, build_boulder_io
        from pybioedit.ui_qt.primer3_dialog import QtPrimer3MainTab

        _app = QApplication.instance() or QApplication([])

        # Build a 780-nt record (13 wrapped lines of 60 nt) with 4 stacked annotations on the last row
        seq = ("ATGCGATCGATCGTAGCTAGCTAGCTGATC" * 26)[:780]
        rec = SequenceRecord.from_str(
            "MultiAnn",
            seq,
            annotations=[
                SequenceAnnotation(label=f"Track{i}", name=f"Track{i}", start=10, end=770, category="Exon")
                for i in range(1, 5)
            ],
        )
        tab = QtPrimer3MainTab(rec, Primer3Config())
        tab.resize(640, 260)
        tab.seq_canvas.resize(600, 180)
        tab.seq_canvas._sync_scrollbars()

        vbar = tab.seq_canvas.verticalScrollBar()
        vbar.setValue(vbar.maximum())
        tab.seq_canvas.grab()  # force paint at bottom scroll position

        # Last row (bases 721..780 -> 0-based 720..779) must be painted with all 4 annotation lanes visible
        self.assertTrue(tab.seq_canvas._line_rects)
        last_y0, last_y1, last_s, last_e = tab.seq_canvas._line_rects[-1]
        self.assertEqual((last_s, last_e), (720, 780))
        self.assertLessEqual(last_y1, tab.seq_canvas.viewport().height())
        last_row_bars = [r for r, _a in tab.seq_canvas._ann_hit_rects if r.top() >= last_y0]
        self.assertEqual(len(last_row_bars), 4)
        self.assertTrue(all(r.bottom() <= tab.seq_canvas.viewport().height() for r in last_row_bars))

        # Selecting 1-based 377..708 and clicking Add Target must store (377, 708) and emit SEQUENCE_TARGET=376,332
        tab.selector._sel_range = (376, 707)  # 0-based inclusive -> 1-based 377..708 (332 bp)
        tab._add_span(tab._targets, "Target")
        self.assertEqual(tab._targets, [(377, 708)])
        self.assertEqual(tab.targets_lb.item(0).text(), "377..708 (332 bp)")

        cfg = Primer3Config()
        tab.apply_to_config(cfg)
        self.assertEqual(cfg.targets, [(377, 708)])
        boulder = build_boulder_io(rec, cfg=cfg)
        self.assertIn("SEQUENCE_TARGET=376,332", boulder)
        tab.close()


if __name__ == "__main__":
    unittest.main()
