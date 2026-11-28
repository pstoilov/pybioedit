"""Tests for v88 Consensus-as-Reference row action in Qt alignment view."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest


class TestQtConsensusReferenceV88(unittest.TestCase):
    def test_consensus_reference_wiring_in_source(self) -> None:
        qt_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt"
        mw_src = (qt_dir / "main_window.py").read_text(encoding="utf-8")
        ac_src = (qt_dir / "alignment_canvas.py").read_text(encoding="utf-8")
        self.assertIn("Set Consensus as Reference Row", mw_src)
        self.assertIn("def set_consensus_as_reference", mw_src)
        self.assertIn("Ref: Consensus", ac_src)
        self.assertIn("self.context_menu_requested.emit(gpos, -1)", ac_src)

    def test_consensus_reference_toggle_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.models import SequenceRecord
        from pybioedit.ui_qt.main_window import QtMainWindow

        app = QApplication.instance() or QApplication([])
        recs = [
            SequenceRecord.from_str("Seq1", "ACGTACGT"),
            SequenceRecord.from_str("Seq2", "ACGAACGT"),
        ]
        win = QtMainWindow(records=recs)
        win.controller.selected_rows = {0}
        win.set_selected_as_reference()
        self.assertEqual(win.controller.reference_row, 0)
        win.set_consensus_as_reference()
        self.assertIsNone(win.controller.reference_row)
        win.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
