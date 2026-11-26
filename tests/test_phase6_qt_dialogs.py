"""Tests for Phase 5 PySide6 dialogs (Preferences, Tool Parameter/Runner, BLAST Viewer, Contig Assembly)."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest


class TestQtDialogsPhase5(unittest.TestCase):
    def test_qt_dialog_modules_define_expected_classes(self) -> None:
        qt_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt"
        expected = {
            "preferences_dialog.py": {"QtPreferencesDialog"},
            "tool_dialogs.py": {
                "QtToolParameterDialog",
                "QtBlastAlignmentViewerDialog",
                "QtToolJobRunnerDialog",
            },
            "contig_dialog.py": {"QtContigAssemblyDialog"},
        }
        for fname, cls_names in expected.items():
            path = qt_dir / fname
            self.assertTrue(path.is_file(), f"Missing {fname}")
            tree = ast.parse(path.read_text(encoding="utf-8"), filename=fname)
            found = {n.name for n in ast.walk(tree) if isinstance(n, ast.ClassDef)}
            self.assertTrue(cls_names.issubset(found), f"Missing {cls_names - found} in {fname}")

    def test_qt_dialogs_instantiate_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.config.preferences import UserPreferences
        from pybioedit.models import SequenceRecord
        from pybioedit.ui_qt.contig_dialog import QtContigAssemblyDialog
        from pybioedit.ui_qt.preferences_dialog import QtPreferencesDialog
        from pybioedit.ui_qt.tool_dialogs import QtToolParameterDialog

        app = QApplication.instance() or QApplication([])
        rec = SequenceRecord.from_str("Seq1", "ACGTACGTACGT")
        p_dlg = QtPreferencesDialog(UserPreferences())
        u_dlg = QtToolParameterDialog("ucsc_api", "UCSC Genome Browser", [])
        c_dlg = QtContigAssemblyDialog([rec])
        for d in (p_dlg, u_dlg, c_dlg):
            d.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
