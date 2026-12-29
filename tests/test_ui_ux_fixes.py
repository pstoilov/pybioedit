"""Regression tests for Sequence Editor Find, Recent Files menu, and independent tool windows."""

from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path

from pybioedit.config.preferences import MAX_RECENT_FILES, UserPreferences, load_preferences, save_preferences
from pybioedit.models import SequenceRecord


class TestRecentFilesPreferences(unittest.TestCase):
    def test_recent_files_dedupe_cap_and_persistence(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            pref_path = Path(td) / "preferences.json"
            prefs = UserPreferences()
            for i in range(MAX_RECENT_FILES + 4):
                prefs.add_recent_file(str(Path(td) / f"seq_{i}.gb"))
            # Re-adding an earlier path moves it to the front without duplicates
            target = str(Path(td) / "seq_5.gb")
            prefs.add_recent_file(target)

            self.assertEqual(len(prefs.recent_files), MAX_RECENT_FILES)
            self.assertEqual(prefs.recent_files[0], os.path.abspath(target))
            self.assertEqual(len(set(prefs.recent_files)), len(prefs.recent_files))

            save_preferences(prefs, path=pref_path)
            reloaded = load_preferences(path=pref_path)
            self.assertEqual(reloaded.recent_files, prefs.recent_files)

            reloaded.clear_recent_files()
            self.assertEqual(reloaded.recent_files, [])


class TestQtUxFixes(unittest.TestCase):
    def test_seq_editor_find_dialog_opens_and_navigates(self) -> None:
        try:
            from PySide6.QtWidgets import QApplication
            from pybioedit.ui_qt.seq_editor_window import QtSequenceEditorWindow
        except Exception as exc:
            self.skipTest(f"PySide6 unavailable: {exc}")

        app = QApplication.instance() or QApplication([])
        self.assertIsNotNone(app)

        rec = SequenceRecord.from_str("TestSeq", "ATGCGAATTCGCTAGCGAATTCATG")
        ed = QtSequenceEditorWindow(rec)
        try:
            self.assertEqual(ed.seq_type, "DNA")
            ed._find_motif()
            self.assertIsNotNone(ed._find_dialog)
            self.assertTrue(ed._find_dialog.isVisible())
            ed._find_dialog.query_ed.setText("GAATTC")
            m = ed._find_dialog.find_next()
            self.assertIsNotNone(m)
            self.assertEqual(ed.controller.selection, (4, 9))
            ed._find_dialog.close()
        finally:
            ed.close()

    def test_recent_files_menu_and_independent_tool_windows(self) -> None:
        try:
            from PySide6.QtWidgets import QApplication
            from pybioedit.ui_qt.digest_window import QtRestrictionDigestWindow
            from pybioedit.ui_qt.main_window import QtMainWindow
            from pybioedit.ui_qt.pcr_window import QtVirtualPcrWindow
            from pybioedit.ui_qt.plasmid_map_window import QtPlasmidMapWindow
            from pybioedit.ui_qt.recombination_dialog import QtRecombinationWindow
            from pybioedit.ui_qt.seq_editor_window import QtSequenceEditorWindow
        except Exception as exc:
            self.skipTest(f"PySide6 unavailable: {exc}")

        app = QApplication.instance() or QApplication([])
        self.assertIsNotNone(app)

        with tempfile.TemporaryDirectory() as td:
            old_cfg = os.environ.get("PYBIOEDIT_CONFIG_DIR")
            os.environ["PYBIOEDIT_CONFIG_DIR"] = td
            try:
                sample_fa = Path(td) / "sample.fasta"
                sample_fa.write_text(">SeqA\nATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG\n", encoding="utf-8")

                mw = QtMainWindow(preferences=UserPreferences())
                try:
                    # Initially empty Recent Files menu
                    self.assertEqual(len(mw.recent_files_menu.actions()), 1)
                    self.assertFalse(mw.recent_files_menu.actions()[0].isEnabled())

                    # Opening via open_recent_file records file and populates menu
                    ok = mw.open_recent_file(str(sample_fa))
                    self.assertTrue(ok)
                    self.assertEqual(len(mw.controller.records), 1)
                    self.assertEqual(mw.preferences.recent_files[0], os.path.abspath(str(sample_fa)))
                    self.assertGreaterEqual(len(mw.recent_files_menu.actions()), 3)  # file + separator + clear

                    # Clear Recent Files resets menu
                    mw._clear_recent_files()
                    self.assertEqual(mw.preferences.recent_files, [])
                    self.assertEqual(len(mw.recent_files_menu.actions()), 1)

                    # All full tool windows open as independent top-level windows (parent() is None)
                    mw.open_sequence_editor()
                    mw.open_plasmid_map()
                    mw.open_virtual_pcr()
                    mw.open_recombination_window()
                    mw.open_restriction_digest()

                    expected_types = (
                        QtSequenceEditorWindow,
                        QtPlasmidMapWindow,
                        QtVirtualPcrWindow,
                        QtRecombinationWindow,
                        QtRestrictionDigestWindow,
                    )
                    for cls in expected_types:
                        matches = [w for w in mw._child_windows if isinstance(w, cls)]
                        self.assertEqual(len(matches), 1, f"Expected 1 {cls.__name__}")
                        self.assertIsNone(
                            matches[0].parent(),
                            f"{cls.__name__} should be an independent top-level window (parent=None)",
                        )

                    # Sequence editor retains owner link so child tools can still open records in main window
                    ed_win = next(w for w in mw._child_windows if isinstance(w, QtSequenceEditorWindow))
                    self.assertIsNotNone(ed_win._find_owner_open_callback())

                    for w in list(mw._child_windows):
                        w.close()
                finally:
                    mw.close()
            finally:
                if old_cfg is None:
                    os.environ.pop("PYBIOEDIT_CONFIG_DIR", None)
                else:
                    os.environ["PYBIOEDIT_CONFIG_DIR"] = old_cfg


if __name__ == "__main__":
    unittest.main()
