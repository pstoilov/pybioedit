"""Tests for v76 Qt SequenceEditor right-click context menu and feature hit-testing."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest


class TestQtSeqEditorContextMenuV76(unittest.TestCase):
    def test_seq_editor_defines_context_menu_and_feature_helpers(self) -> None:
        se_path = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt" / "seq_editor_window.py"
        tree = ast.parse(se_path.read_text(encoding="utf-8"), filename="seq_editor_window.py")
        methods = {n.name for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}
        for expected in (
            "_hit_test_annotation",
            "mouseDoubleClickEvent",
            "_build_context_menu",
            "_show_context_menu",
            "select_feature_sequence",
            "add_feature_at",
            "edit_annotation_at",
            "delete_annotation_at",
        ):
            self.assertIn(expected, methods)

    def test_seq_editor_context_menu_actions_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.models import SequenceAnnotation, SequenceRecord
        from pybioedit.ui_qt.seq_editor_window import QtSequenceEditorWindow

        app = QApplication.instance() or QApplication([])
        rec = SequenceRecord.from_str("Seq1", "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG")
        rec.annotations.append(
            SequenceAnnotation(label="CDS1", name="CDS1", start=1, end=18, category="CDS")
        )
        win = QtSequenceEditorWindow(rec)
        menu = win._build_context_menu(ann_idx=0, clicked_idx=5)
        labels = [a.text() for a in menu.actions() if a.text()]
        self.assertTrue(any("Add Feature" in t for t in labels))
        self.assertIn("Select Feature Sequence 'CDS1'", labels)
        self.assertIn("Edit Feature 'CDS1'...", labels)
        self.assertIn("Delete Feature 'CDS1'", labels)
        for basic in ("Cut", "Copy", "Paste", "Delete", "Select All", "Undo", "Redo"):
            self.assertIn(basic, labels)

        win.select_feature_sequence(0)
        self.assertEqual(win.controller.normalized_selection(), (0, 17))
        win.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
