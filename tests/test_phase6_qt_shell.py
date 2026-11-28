"""Tests for Phase 3 PySide6 app shell, QtAwesome icon registry, and CLI backend selection."""

from __future__ import annotations

import importlib.util
import os
from unittest import mock
from pathlib import Path
import unittest

from pybioedit.__main__ import build_arg_parser
from pybioedit.ui_qt.icons import QT_ICON_MAP


class TestQtShellPhase3(unittest.TestCase):
    def test_cli_parser_supports_backend_flag(self) -> None:
        with mock.patch.dict(os.environ, {}, clear=False):
            os.environ.pop("PYBIOEDIT_BACKEND", None)
            parser = build_arg_parser()
            ns_default = parser.parse_args([])
            self.assertEqual(ns_default.backend, "qt")
        ns_qt = parser.parse_args(["--backend", "qt", "sample.fasta"])
        self.assertEqual(ns_qt.backend, "qt")
        self.assertEqual(ns_qt.files, ["sample.fasta"])

        ns_tk = parser.parse_args(["--backend", "tk"])
        self.assertEqual(ns_tk.backend, "tk")

    def test_qtawesome_icon_registry_and_pyproject_extras(self) -> None:
        required_keys = (
            "file.new",
            "file.open",
            "file.save",
            "edit.undo",
            "edit.redo",
            "view.zoom_in",
            "view.zoom_out",
            "tool.contig",
            "tool.blast",
            "tool.ucsc",
        )
        for k in required_keys:
            self.assertIn(k, QT_ICON_MAP)
            self.assertTrue(QT_ICON_MAP[k].startswith("mdi6."))

        pyproj = (Path(__file__).resolve().parents[1] / "pyproject.toml").read_text(encoding="utf-8")
        self.assertIn("PySide6>=6.6,<6.12; python_version < '3.12'", pyproj)
        self.assertIn("PySide6>=6.6; python_version >= '3.12'", pyproj)
        self.assertIn("qtawesome", pyproj)

    def test_qt_main_window_instantiates_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.models import SequenceRecord
        from pybioedit.ui_qt.main_window import QtMainWindow

        app = QApplication.instance() or QApplication([])
        win = QtMainWindow(records=[SequenceRecord.from_str("Seq1", "ACGTACGT")])
        self.assertEqual(len(win.controller.records), 1)
        win.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
