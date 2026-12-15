"""Tests for drag-and-drop file handling on QtMainWindow."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import tempfile
import unittest

from pybioedit.controllers import AlignmentController
from pybioedit.io.registry import read_sequence_file
from pybioedit.models import SequenceRecord

REPO_ROOT = Path(__file__).resolve().parents[1]
MAIN_WINDOW_PATH = REPO_ROOT / "src/pybioedit/ui_qt/main_window.py"


class TestDragAndDrop(unittest.TestCase):
    def test_main_window_enables_drops_and_implements_handlers(self) -> None:
        src = MAIN_WINDOW_PATH.read_text(encoding="utf-8")
        self.assertIn("self.setAcceptDrops(True)", src)
        self.assertIn("def dragEnterEvent(self, event) -> None:", src)
        self.assertIn("def dragMoveEvent(self, event) -> None:", src)
        self.assertIn("text/uri-list", src)
        self.assertIn("def dropEvent(self, event) -> None:", src)
        self.assertIn("def _handle_dropped_paths(self, paths: list[str]) -> None:", src)

    def test_handle_dropped_paths_appends_to_target_window(self) -> None:
        # Extract _handle_dropped_paths and run headless against a temp FASTA file
        src = MAIN_WINDOW_PATH.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(MAIN_WINDOW_PATH))
        lines = src.splitlines()
        method_src = None
        for node in tree.body:
            if isinstance(node, ast.ClassDef) and node.name == "QtMainWindow":
                for item in node.body:
                    if isinstance(item, ast.FunctionDef) and item.name == "_handle_dropped_paths":
                        block = lines[item.lineno - 1 : item.end_lineno]
                        method_src = "\n".join(ln[4:] if ln.startswith("    ") else ln for ln in block)
        self.assertIsNotNone(method_src)

        ns: dict = {
            "os": __import__("os"),
            "Path": Path,
            "SequenceRecord": SequenceRecord,
            "read_sequence_file": read_sequence_file,
        }
        exec(method_src, ns)
        handle_dropped = ns["_handle_dropped_paths"]

        class _DummyStatus:
            def __init__(self) -> None:
                self.msg = ""

            def showMessage(self, m: str) -> None:
                self.msg = m

        class _DummyWin:
            def __init__(self, initial: list[SequenceRecord]) -> None:
                self.controller = AlignmentController(records=initial)
                self._status = _DummyStatus()
                self.detected = False
                self.refreshed = False

            def statusBar(self) -> _DummyStatus:
                return self._status

            def _apply_detected_seq_type(self, _recs) -> None:
                self.detected = True

            def _refresh_canvas(self) -> None:
                self.refreshed = True

        with tempfile.TemporaryDirectory() as tmp:
            fa = Path(tmp) / "dropped.fasta"
            fa.write_text(">Dropped1\nATGGCCATTGTA\n>Dropped2\nATGGCCATTGTT\n", encoding="utf-8")

            # Drop onto non-empty window -> appends in place
            win = _DummyWin([SequenceRecord.from_str("Existing", "ACGTACGT")])
            handle_dropped(win, [str(fa)])
            self.assertEqual([r.name for r in win.controller.records], ["Existing", "Dropped1", "Dropped2"])
            self.assertTrue(win.controller.is_dirty)
            self.assertTrue(win.refreshed)
            self.assertIn("Appended 2 sequence(s)", win.statusBar().msg)

            # Drop onto empty window -> appends and auto-detects seq type
            empty_win = _DummyWin([])
            handle_dropped(empty_win, [str(fa)])
            self.assertEqual([r.name for r in empty_win.controller.records], ["Dropped1", "Dropped2"])
            self.assertTrue(empty_win.detected)

    def test_live_qt_accept_drops_enabled_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.main_window import QtMainWindow

        app = QApplication.instance() or QApplication([])
        self.assertIsNotNone(app)
        mw = QtMainWindow()
        self.assertTrue(mw.acceptDrops())
        mw.close()


    def test_wayland_uri_list_fallback_extracts_local_paths(self) -> None:
        # Simulate Wayland QMimeData where hasUrls() is False or urls() is empty,
        # but text/uri-list contains file:// URIs.
        src = MAIN_WINDOW_PATH.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(MAIN_WINDOW_PATH))
        lines = src.splitlines()
        method_src = None
        for node in tree.body:
            if isinstance(node, ast.ClassDef) and node.name == "QtMainWindow":
                for item in node.body:
                    if isinstance(item, ast.FunctionDef) and item.name == "_extract_local_paths_from_mime":
                        block = lines[item.lineno - 1 : item.end_lineno]
                        method_src = "\n".join(ln[4:] if ln.startswith("    ") else ln for ln in block)
        self.assertIsNotNone(method_src)

        from urllib.parse import unquote, urlparse

        class _FakeQUrl:
            def __init__(self, raw: str) -> None:
                self._raw = raw
                self._parsed = urlparse(raw)

            def isLocalFile(self) -> bool:
                return self._parsed.scheme == "file"

            def toLocalFile(self) -> str:
                return unquote(self._parsed.path) if self.isLocalFile() else ""

        class _FakeWaylandMime:
            def hasUrls(self) -> bool:
                return False

            def urls(self):
                return []

            def hasFormat(self, fmt: str) -> bool:
                return fmt == "text/uri-list"

            def data(self, _fmt: str) -> bytes:
                return b"# comment\r\nfile:///home/user/seq%201.fasta\r\nfile:///home/user/seq2.gb\r\n"

            def hasText(self) -> bool:
                return False

            def text(self) -> str:
                return ""

        ns: dict = {"os": __import__("os"), "QUrl": _FakeQUrl}
        exec(method_src, ns)
        extract = ns["_extract_local_paths_from_mime"]
        paths = extract(_FakeWaylandMime())
        self.assertEqual(paths, ["/home/user/seq 1.fasta", "/home/user/seq2.gb"])

if __name__ == "__main__":
    unittest.main()
