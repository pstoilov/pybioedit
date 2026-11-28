"""Tests for v77 Qt Sanger Trace & Variant Caller parity."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest


class TestQtTraceParityV77(unittest.TestCase):
    def test_trace_window_defines_parity_methods(self) -> None:
        tr_path = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt" / "trace_window.py"
        tree = ast.parse(tr_path.read_text(encoding="utf-8"), filename="trace_window.py")
        methods = {n.name for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}
        for expected in (
            "wheelEvent",
            "keyPressEvent",
            "step_peak",
            "ensure_peak_visible",
            "apply_iupac_to_trace",
            "open_trace",
            "_adjust_gain",
            "_build_context_menu",
            "refresh_icons",
        ):
            self.assertIn(expected, methods)

    def test_trace_and_variant_caller_parity_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.io.trace_io import build_demo_chromatogram
        from pybioedit.models import SequenceRecord
        from pybioedit.ui_qt.trace_window import QtChromatogramWindow, QtVariantCallerDialog

        app = QApplication.instance() or QApplication([])
        chrom = build_demo_chromatogram()
        win = QtChromatogramWindow(chrom)
        win._adjust_gain(1.25)
        self.assertGreater(win.canvas.y_gain, 1.0)
        menu = win._build_context_menu(clicked_sample=10)
        labels = [a.text() for a in menu.actions() if a.text()]
        self.assertTrue(any("Add Base at Sample 10" in t for t in labels))
        self.assertTrue(any("Delete Selected Base" in t for t in labels))

        ref = SequenceRecord.from_str("Ref", "".join(chrom.bases))
        vc = QtVariantCallerDialog(chrom, reference_records=[ref])
        vc.run_variant_calling()
        vc.close()
        win.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
