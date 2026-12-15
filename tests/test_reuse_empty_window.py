"""Tests for reuse-if-empty window behavior on QtMainWindow."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest

from pybioedit.controllers import AlignmentController
from pybioedit.models import SequenceRecord

REPO_ROOT = Path(__file__).resolve().parents[1]
MAIN_WINDOW_PATH = REPO_ROOT / "src/pybioedit/ui_qt/main_window.py"


class _DummyStatusBar:
    def __init__(self) -> None:
        self.last_message: str = ""

    def showMessage(self, msg: str) -> None:
        self.last_message = msg


class _DummyMainWindow:
    """Lightweight stand-in for QtMainWindow to test _is_empty_window headless."""

    def __init__(self, records=None, current_file=None) -> None:
        self.controller = AlignmentController(records=records or [])
        self.current_file = current_file
        self.preferences = None
        self._child_windows: list = []
        self._status = _DummyStatusBar()
        self.detected_called: bool = False
        self.refreshed_called: bool = False

    def statusBar(self) -> _DummyStatusBar:
        return self._status

    def _apply_detected_seq_type(self, _records) -> None:
        self.detected_called = True

    def _refresh_canvas(self) -> None:
        self.refreshed_called = True


def _extract_method_source(class_name: str, method_name: str) -> str:
    src = MAIN_WINDOW_PATH.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(MAIN_WINDOW_PATH))
    lines = src.splitlines()
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and node.name == class_name:
            for item in node.body:
                if isinstance(item, ast.FunctionDef) and item.name == method_name:
                    block = lines[item.lineno - 1 : item.end_lineno]
                    # Dedent by 4 spaces
                    return "\n".join(ln[4:] if ln.startswith("    ") else ln for ln in block)
    raise AssertionError(f"Could not find {class_name}.{method_name}")


class TestReuseEmptyWindow(unittest.TestCase):
    def _load_headless_methods(self):
        ns: dict = {}
        exec(_extract_method_source("QtMainWindow", "_is_empty_window"), ns)
        exec(_extract_method_source("QtMainWindow", "open_records_or_reuse"), ns)
        return ns["_is_empty_window"], ns["open_records_or_reuse"]

    def test_is_empty_window_guards_records_file_undo_and_dirty(self) -> None:
        is_empty, _open_or_reuse = self._load_headless_methods()

        # 1. Truly empty & untouched window -> True
        win = _DummyMainWindow()
        self.assertTrue(is_empty(win))

        # 2. Has records -> False
        win_recs = _DummyMainWindow(records=[SequenceRecord.from_str("S1", "ACGT")])
        self.assertFalse(is_empty(win_recs))

        # 3. Has current_file -> False
        win_file = _DummyMainWindow(current_file="untitled.fasta")
        self.assertFalse(is_empty(win_file))

        # 4. Empty records, but non-empty undo_stack (e.g. user deleted all sequences) -> False
        win_undo = _DummyMainWindow(records=[SequenceRecord.from_str("S1", "ACGT")])
        win_undo.controller.push_undo()
        win_undo.controller.records.clear()
        win_undo.controller.mark_clean()
        self.assertEqual(len(win_undo.controller.records), 0)
        self.assertTrue(len(win_undo.controller.undo_stack) > 0)
        self.assertFalse(is_empty(win_undo))

        # 5. Empty records and empty undo_stack, but is_dirty=True -> False
        win_dirty = _DummyMainWindow()
        win_dirty.controller.mark_dirty()
        self.assertFalse(is_empty(win_dirty))

    def test_open_records_or_reuse_reuses_empty_window_and_preserves_non_empty(self) -> None:
        is_empty, open_or_reuse = self._load_headless_methods()

        # Bind _is_empty_window onto _DummyMainWindow
        _DummyMainWindow._is_empty_window = is_empty  # type: ignore[attr-defined]

        created_windows: list[_DummyMainWindow] = []

        class _FakeQtMainWindow(_DummyMainWindow):
            def __init__(self, records=None, current_file=None, preferences=None) -> None:
                super().__init__(records=records, current_file=current_file)
                self.shown = False
                created_windows.append(self)

            def show(self) -> None:
                self.shown = True

        # Inject fake QtMainWindow into function globals
        open_or_reuse.__globals__["QtMainWindow"] = _FakeQtMainWindow

        # A. Empty window is reused in place
        empty_win = _DummyMainWindow()
        incoming = [SequenceRecord.from_str("Imported_1", "ATGGCC")]
        target = open_or_reuse(empty_win, incoming, current_file="imported.fasta", status_message="Loaded")
        self.assertIs(target, empty_win)
        self.assertEqual(len(created_windows), 0)
        self.assertEqual(empty_win.current_file, "imported.fasta")
        self.assertEqual([r.name for r in empty_win.controller.records], ["Imported_1"])
        self.assertFalse(empty_win.controller.is_dirty)
        self.assertTrue(empty_win.detected_called)
        self.assertTrue(empty_win.refreshed_called)
        self.assertEqual(empty_win.statusBar().last_message, "Loaded")

        # B. Now that empty_win is non-empty, opening again preserves it and opens a new window
        incoming2 = [SequenceRecord.from_str("Imported_2", "GGGCCC")]
        target2 = open_or_reuse(empty_win, incoming2, current_file="second.fasta", status_message="Opened new")
        self.assertIsNot(target2, empty_win)
        self.assertEqual(len(created_windows), 1)
        self.assertTrue(created_windows[0].shown)
        self.assertIn(target2, empty_win._child_windows)
        self.assertEqual([r.name for r in empty_win.controller.records], ["Imported_1"])
        self.assertEqual([r.name for r in target2.controller.records], ["Imported_2"])

        # C. Empty window with non-empty undo_stack is NOT reused
        undo_win = _DummyMainWindow(records=[SequenceRecord.from_str("Old", "AAAA")])
        undo_win.controller.push_undo()
        undo_win.controller.records.clear()
        target3 = open_or_reuse(undo_win, incoming2, current_file="third.fasta")
        self.assertIsNot(target3, undo_win)
        self.assertEqual(len(undo_win.controller.records), 0)
        self.assertEqual(len(created_windows), 2)

    def test_source_wiring_covers_expected_paths_and_excludes_new_and_import(self) -> None:
        src = MAIN_WINDOW_PATH.read_text(encoding="utf-8")
        self.assertIn("def _is_empty_window(self) -> bool:", src)
        self.assertIn("def open_records_or_reuse(", src)
        # All 7 applicable open-in-new-window call sites use open_records_or_reuse
        self.assertGreaterEqual(src.count("self.open_records_or_reuse("), 7)

        # File -> New Empty Alignment must still always create a new QtMainWindow
        new_win_src = _extract_method_source("QtMainWindow", "new_alignment_window")
        self.assertIn("QtMainWindow(records=[], current_file=None", new_win_src)
        self.assertNotIn("open_records_or_reuse", new_win_src)

        # File -> Import Sequences must still append into current window
        imp_src = _extract_method_source("QtMainWindow", "import_sequences")
        self.assertIn("self.controller.records.extend(recs)", imp_src)
        self.assertNotIn("open_records_or_reuse", imp_src)

    def test_live_qt_reuse_empty_window_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.main_window import QtMainWindow

        app = QApplication.instance() or QApplication([])
        self.assertIsNotNone(app)

        # 1. Empty untouched window reuses itself
        mw = QtMainWindow(records=[], current_file=None)
        self.assertTrue(mw._is_empty_window())
        rec1 = SequenceRecord.from_str("SeqA", "ACGTACGT")
        out1 = mw.open_records_or_reuse([rec1], current_file="seq_a.fasta", status_message="Loaded SeqA")
        self.assertIs(out1, mw)
        self.assertEqual(mw.current_file, "seq_a.fasta")
        self.assertEqual([r.name for r in mw.controller.records], ["SeqA"])
        self.assertFalse(mw.controller.is_dirty)
        self.assertIn("seq_a.fasta", mw.windowTitle())

        # 2. Non-empty window preserves its data and opens a new window
        rec2 = SequenceRecord.from_str("SeqB", "TTTTGGGG")
        out2 = mw.open_records_or_reuse([rec2], current_file="seq_b.fasta")
        self.assertIsNot(out2, mw)
        self.assertEqual([r.name for r in mw.controller.records], ["SeqA"])
        self.assertEqual([r.name for r in out2.controller.records], ["SeqB"])

        # 3. Undo-stack guard prevents reuse
        mw_undo = QtMainWindow(records=[SequenceRecord.from_str("Tmp", "AAAA")], current_file=None)
        mw_undo.controller.push_undo()
        mw_undo.controller.records.clear()
        self.assertFalse(mw_undo._is_empty_window())
        out3 = mw_undo.open_records_or_reuse([rec2], current_file="seq_c.fasta")
        self.assertIsNot(out3, mw_undo)

        for w in (mw, out2, mw_undo, out3):
            w.controller.mark_clean()
            w.close()


if __name__ == "__main__":
    unittest.main()
