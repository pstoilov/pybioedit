"""Regression tests for v73 Qt fixes: dark-mode icons, seq-editor selection, multi-exon features, Primer3 actions."""

from __future__ import annotations

import ast
from pathlib import Path
import unittest
from unittest import mock

from pybioedit.models import SequenceAnnotation
from pybioedit.ui_qt.icons import DARK_ICON_COLORS, LIGHT_ICON_COLORS, is_dark_ui_theme, resolve_icon_colors


class TestQtRegressionsV73(unittest.TestCase):
    def test_dark_theme_resolves_light_icon_colors(self) -> None:
        self.assertTrue(is_dark_ui_theme("BioEdit Dark"))
        self.assertEqual(resolve_icon_colors("BioEdit Dark"), DARK_ICON_COLORS)
        # Isolate Classic Light check from host OS dark-mode QApplication palette
        try:
            from PySide6.QtWidgets import QApplication
        except Exception:
            self.assertEqual(resolve_icon_colors("Classic Light"), LIGHT_ICON_COLORS)
        else:
            with mock.patch.object(QApplication, "instance", return_value=None):
                self.assertEqual(resolve_icon_colors("Classic Light"), LIGHT_ICON_COLORS)

    def test_multi_exon_annotation_packs_with_distinct_segments(self) -> None:
        qt_se = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt" / "seq_editor_window.py"
        tree = ast.parse(qt_se.read_text(encoding="utf-8"))
        fn_node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "_pack_line_annotations")
        ns = {}
        exec(compile(ast.Module(body=[fn_node], type_ignores=[]), "<pack>", "exec"), ns)
        pack = ns["_pack_line_annotations"]

        cdna = SequenceAnnotation(
            label="cDNA",
            name="Multi-exon cDNA",
            start=5,
            end=55,
            category="CDS",
            segments=[(5, 15), (30, 40), (48, 55)],
        )
        placed = pack([cdna], 0, 60, seq_len=100)
        self.assertEqual(len(placed), 1)
        _lane, clip_s, clip_e, segs, ann = placed[0]
        self.assertEqual((clip_s, clip_e), (4, 54))
        self.assertEqual(segs, [(5, 15), (30, 40), (48, 55)])
        self.assertEqual(ann.label, "cDNA")

    def test_seq_editor_canvas_implements_drag_selection_and_primer3_runner_has_actions(self) -> None:
        qt_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt"
        se_tree = ast.parse((qt_dir / "seq_editor_window.py").read_text(encoding="utf-8"))
        se_methods = {n.name for n in ast.walk(se_tree) if isinstance(n, ast.FunctionDef)}
        for m in ("mouseMoveEvent", "mouseReleaseEvent", "_xy_to_seq_idx", "refresh_icons"):
            self.assertIn(m, se_methods)

        td_tree = ast.parse((qt_dir / "tool_dialogs.py").read_text(encoding="utf-8"))
        td_methods = {n.name for n in ast.walk(td_tree) if isinstance(n, ast.FunctionDef)}
        for m in (
            "_apply_selected_primer3_annotations",
            "_build_primer3_sequence_records",
            "_export_primer3_to_alignment",
        ):
            self.assertIn(m, td_methods)


if __name__ == "__main__":
    unittest.main()
