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

    def test_handle_dropped_trace_uses_open_chrom_window(self) -> None:
        src = MAIN_WINDOW_PATH.read_text(encoding="utf-8")
        self.assertNotIn("_append_from_trace", src)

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
            "load_chromatogram_file": lambda p: {"path": p},
        }
        exec(compile(method_src, str(MAIN_WINDOW_PATH), "exec"), ns)
        handle_fn = ns["_handle_dropped_paths"]

        class _StatusBar:
            def __init__(self) -> None:
                self.msg = ""

            def showMessage(self, msg: str) -> None:
                self.msg = msg

        class _DummyWindow:
            def __init__(self) -> None:
                self.controller = AlignmentController()
                self._status = _StatusBar()
                self.opened_chroms: list[dict] = []

            def statusBar(self):
                return self._status

            def _open_chrom_window(self, chrom) -> None:
                self.opened_chroms.append(chrom)

        with tempfile.TemporaryDirectory() as tmp:
            ab1_path = Path(tmp) / "sample.ab1"
            scf_path = Path(tmp) / "sample.scf"
            ab1_path.write_bytes(b"ABIF")
            scf_path.write_bytes(b".scf")

            win = _DummyWindow()
            handle_fn(win, [str(ab1_path), str(scf_path)])

            self.assertEqual(len(win.opened_chroms), 2)
            self.assertEqual(win.opened_chroms[0]["path"], str(ab1_path))
            self.assertEqual(win.opened_chroms[1]["path"], str(scf_path))
            self.assertIn("Opened 2 trace file(s)", win._status.msg)

    def test_trace_window_enables_drops_and_replaces_in_place(self) -> None:
        trace_win_path = REPO_ROOT / "src/pybioedit/ui_qt/trace_window.py"
        src = trace_win_path.read_text(encoding="utf-8")
        self.assertIn("self.setAcceptDrops(True)", src)
        self.assertIn("def dragEnterEvent(self, event) -> None:", src)
        self.assertIn("def dragMoveEvent(self, event) -> None:", src)
        self.assertIn("def dropEvent(self, event) -> None:", src)
        self.assertIn("def load_trace_path(self, path: str) -> bool:", src)
        self.assertIn("def _handle_dropped_paths(self, paths: list[str]) -> bool:", src)

        tree = ast.parse(src, filename=str(trace_win_path))
        lines = src.splitlines()
        method_src = None
        for node in tree.body:
            if isinstance(node, ast.ClassDef) and node.name == "QtChromatogramWindow":
                for item in node.body:
                    if isinstance(item, ast.FunctionDef) and item.name == "_handle_dropped_paths":
                        block = lines[item.lineno - 1 : item.end_lineno]
                        method_src = "\n".join(ln[4:] if ln.startswith("    ") else ln for ln in block)
        self.assertIsNotNone(method_src)

        ns: dict = {"os": __import__("os"), "Path": Path}
        exec(compile(method_src, str(trace_win_path), "exec"), ns)
        handle_fn = ns["_handle_dropped_paths"]

        class _StatusBar:
            def __init__(self) -> None:
                self.msg = ""

            def showMessage(self, msg: str) -> None:
                self.msg = msg

        class _DummyTraceWindow:
            def __init__(self) -> None:
                self._status = _StatusBar()
                self.loaded_paths: list[str] = []

            def statusBar(self):
                return self._status

            def load_trace_path(self, path: str) -> bool:
                self.loaded_paths.append(path)
                return True

        with tempfile.TemporaryDirectory() as tmp:
            fasta_path = Path(tmp) / "not_a_trace.fasta"
            ab1_path = Path(tmp) / "next_read.ab1"
            fasta_path.write_text(">s1\nATGC\n", encoding="utf-8")
            ab1_path.write_bytes(b"ABIF")

            win = _DummyTraceWindow()
            self.assertFalse(handle_fn(win, [str(fasta_path)]))
            self.assertEqual(win.loaded_paths, [])
            self.assertIn(".ab1", win._status.msg)

            self.assertTrue(handle_fn(win, [str(fasta_path), str(ab1_path)]))
            self.assertEqual(win.loaded_paths, [str(ab1_path)])

    def test_trace_window_confirms_before_replacing_dirty_trace(self) -> None:
        trace_win_path = REPO_ROOT / "src/pybioedit/ui_qt/trace_window.py"
        src = trace_win_path.read_text(encoding="utf-8")
        self.assertIn("def _confirm_discard_changes(self, action_text: str =", src)
        self.assertIn("if not self._confirm_discard_changes():", src)

        tree = ast.parse(src, filename=str(trace_win_path))
        lines = src.splitlines()
        extracted: dict[str, str] = {}
        for node in tree.body:
            if isinstance(node, ast.ClassDef) and node.name == "QtChromatogramWindow":
                for item in node.body:
                    if isinstance(item, ast.FunctionDef) and item.name in ("_confirm_discard_changes", "load_trace_path"):
                        block = lines[item.lineno - 1 : item.end_lineno]
                        extracted[item.name] = "\n".join(ln[4:] if ln.startswith("    ") else ln for ln in block)
        self.assertIn("_confirm_discard_changes", extracted)
        self.assertIn("load_trace_path", extracted)

        class _StdBtn:
            Yes = 1
            No = 2

        class _FakeMsgBox:
            StandardButton = _StdBtn
            next_answer = _StdBtn.No
            prompts: list[str] = []

            @classmethod
            def question(cls, _parent, title, text, _buttons, _default):
                cls.prompts.append(f"{title}: {text}")
                return cls.next_answer

            @classmethod
            def critical(cls, _parent, _title, _text):
                pass

        class _FakeChrom:
            def __init__(self, name: str) -> None:
                self.name = name

        class _FakeController:
            def __init__(self, chrom) -> None:
                self.chrom = chrom

        class _FakeViewport:
            def update(self) -> None:
                pass

        class _FakeCanvas:
            def __init__(self) -> None:
                self.controller = None

            def _sync_scrollbars(self) -> None:
                pass

            def viewport(self):
                return _FakeViewport()

        ns: dict = {
            "QMessageBox": _FakeMsgBox,
            "TraceController": _FakeController,
            "load_chromatogram_file": lambda p: _FakeChrom(Path(p).stem),
        }
        exec(compile(extracted["_confirm_discard_changes"], str(trace_win_path), "exec"), ns)
        exec(compile(extracted["load_trace_path"], str(trace_win_path), "exec"), ns)

        class _DummyWin:
            def __init__(self, dirty: bool) -> None:
                self._is_dirty = dirty
                self.controller = _FakeController(_FakeChrom("orig_read"))
                self.canvas = _FakeCanvas()
                self.titles: list[str] = []

            def _confirm_discard_changes(self) -> bool:
                return ns["_confirm_discard_changes"](self)

            def _update_title(self) -> None:
                self.titles.append(f"{self.controller.chrom.name}{'*' if self._is_dirty else ''}")

            def _refresh_status(self) -> None:
                pass

        # Dirty trace + user clicks No -> does not replace
        _FakeMsgBox.prompts.clear()
        _FakeMsgBox.next_answer = _StdBtn.No
        w1 = _DummyWin(dirty=True)
        self.assertFalse(ns["load_trace_path"](w1, "/tmp/next_read.ab1"))
        self.assertEqual(len(_FakeMsgBox.prompts), 1)
        self.assertEqual(w1.controller.chrom.name, "orig_read")
        self.assertTrue(w1._is_dirty)

        # Dirty trace + user clicks Yes -> replaces and clears dirty flag
        _FakeMsgBox.prompts.clear()
        _FakeMsgBox.next_answer = _StdBtn.Yes
        w2 = _DummyWin(dirty=True)
        self.assertTrue(ns["load_trace_path"](w2, "/tmp/next_read.ab1"))
        self.assertEqual(len(_FakeMsgBox.prompts), 1)
        self.assertEqual(w2.controller.chrom.name, "next_read")
        self.assertFalse(w2._is_dirty)

        # Clean trace -> replaces without prompting
        _FakeMsgBox.prompts.clear()
        w3 = _DummyWin(dirty=False)
        self.assertTrue(ns["load_trace_path"](w3, "/tmp/third_read.ab1"))
        self.assertEqual(_FakeMsgBox.prompts, [])
        self.assertEqual(w3.controller.chrom.name, "third_read")

    def test_trace_window_close_event_confirms_when_dirty(self) -> None:
        trace_win_path = REPO_ROOT / "src/pybioedit/ui_qt/trace_window.py"
        src = trace_win_path.read_text(encoding="utf-8")
        self.assertIn("def closeEvent(self, event) -> None:", src)

        tree = ast.parse(src, filename=str(trace_win_path))
        lines = src.splitlines()
        extracted: dict[str, str] = {}
        for node in tree.body:
            if isinstance(node, ast.ClassDef) and node.name == "QtChromatogramWindow":
                for item in node.body:
                    if isinstance(item, ast.FunctionDef) and item.name in ("_confirm_discard_changes", "closeEvent"):
                        block = lines[item.lineno - 1 : item.end_lineno]
                        extracted[item.name] = "\n".join(ln[4:] if ln.startswith("    ") else ln for ln in block)
        self.assertIn("closeEvent", extracted)

        class _StdBtn:
            Yes = 1
            No = 2

        class _FakeMsgBox:
            StandardButton = _StdBtn
            next_answer = _StdBtn.No
            prompts: list[str] = []

            @classmethod
            def question(cls, _parent, title, text, _buttons, _default):
                cls.prompts.append(f"{title}: {text}")
                return cls.next_answer

        class _FakeEvent:
            def __init__(self) -> None:
                self.accepted = False
                self.ignored = False

            def accept(self) -> None:
                self.accepted = True

            def ignore(self) -> None:
                self.ignored = True

        class _FakeChrom:
            name = "edited_read"

        class _FakeController:
            chrom = _FakeChrom()

        ns: dict = {"QMessageBox": _FakeMsgBox}
        exec(compile(extracted["_confirm_discard_changes"], str(trace_win_path), "exec"), ns)
        exec(compile(extracted["closeEvent"], str(trace_win_path), "exec"), ns)

        class _DummyWin:
            def __init__(self, dirty: bool) -> None:
                self._is_dirty = dirty
                self.controller = _FakeController()

            def _confirm_discard_changes(self, action_text: str = "Replace the current trace") -> bool:
                return ns["_confirm_discard_changes"](self, action_text)

        # Dirty + No -> ignore close
        _FakeMsgBox.prompts.clear()
        _FakeMsgBox.next_answer = _StdBtn.No
        ev1 = _FakeEvent()
        ns["closeEvent"](_DummyWin(dirty=True), ev1)
        self.assertTrue(ev1.ignored)
        self.assertFalse(ev1.accepted)
        self.assertEqual(len(_FakeMsgBox.prompts), 1)
        self.assertIn("Close the Trace Viewer", _FakeMsgBox.prompts[0])

        # Dirty + Yes -> accept close
        _FakeMsgBox.prompts.clear()
        _FakeMsgBox.next_answer = _StdBtn.Yes
        ev2 = _FakeEvent()
        ns["closeEvent"](_DummyWin(dirty=True), ev2)
        self.assertTrue(ev2.accepted)
        self.assertFalse(ev2.ignored)
        self.assertEqual(len(_FakeMsgBox.prompts), 1)

        # Clean -> accept close without prompting
        _FakeMsgBox.prompts.clear()
        ev3 = _FakeEvent()
        ns["closeEvent"](_DummyWin(dirty=False), ev3)
        self.assertTrue(ev3.accepted)
        self.assertFalse(ev3.ignored)
        self.assertEqual(_FakeMsgBox.prompts, [])

if __name__ == "__main__":
    unittest.main()
