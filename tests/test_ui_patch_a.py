"""Unit tests for Patch A: Open in New Window, Shift+Click range select, Degap, and Grouped Shortcuts."""

from __future__ import annotations

import unittest
from pathlib import Path

from pybioedit.config.keybindings import (
    ACTION_GROUPS,
    ACTION_LABELS,
    DEFAULT_KEYBINDINGS,
    detect_shortcut_conflicts,
    portable_to_tk_shortcut,
    tk_shortcut_to_portable,
)
from pybioedit.config.preferences import UserPreferences
from pybioedit.controllers.alignment_controller import AlignmentController
from pybioedit.models import SequenceRecord


class TestUiPatchA(unittest.TestCase):
    def test_degap_selected_sequences_and_undo(self) -> None:
        r1 = SequenceRecord.from_str("Seq1", "A-C.G--T")
        r2 = SequenceRecord.from_str("Seq2", "G--T..A-")
        r2.locked = True
        r3 = SequenceRecord.from_str("Seq3", "TT--AA")
        ctrl = AlignmentController(records=[r1, r2, r3])
        ctrl.selected_rows = {0, 1}

        mod_seqs, removed = ctrl.degap_selected_sequences()
        self.assertEqual(mod_seqs, 1)
        self.assertEqual(removed, 4)
        self.assertEqual(ctrl.records[0].sequence_str, "ACGT")
        # Locked sequence must remain unchanged
        self.assertEqual(ctrl.records[1].sequence_str, "G--T..A-")
        # Unselected sequence must remain unchanged
        self.assertEqual(ctrl.records[2].sequence_str, "TT--AA")

        # Undo restores gaps
        self.assertTrue(ctrl.undo())
        self.assertEqual(ctrl.records[0].sequence_str, "A-C.G--T")

    def test_degap_no_gaps_is_noop(self) -> None:
        r1 = SequenceRecord.from_str("Seq1", "ACGT")
        ctrl = AlignmentController(records=[r1])
        ctrl.selected_rows = {0}
        self.assertEqual(ctrl.degap_selected_sequences(), (0, 0))
        self.assertFalse(ctrl.undo())

    def test_action_groups_cover_all_action_labels_and_unassigned_actions(self) -> None:
        grouped_ids = [aid for _grp, ids in ACTION_GROUPS for aid in ids]
        self.assertEqual(len(grouped_ids), len(set(grouped_ids)), "Duplicate action ID in ACTION_GROUPS")
        self.assertEqual(set(grouped_ids), set(ACTION_LABELS.keys()))
        self.assertTrue(set(DEFAULT_KEYBINDINGS.keys()).issubset(set(ACTION_LABELS.keys())))

        # Every entry in DEFAULT_KEYBINDINGS must roundtrip cleanly to a non-empty portable chord
        for act_id, tk_seq in DEFAULT_KEYBINDINGS.items():
            portable = tk_shortcut_to_portable(tk_seq)
            self.assertTrue(portable, f"Empty portable shortcut for {act_id}")
            self.assertEqual(portable_to_tk_shortcut(portable), tk_seq)

        # Unassigned actions exist in ACTION_LABELS without default shortcuts
        unassigned = set(ACTION_LABELS.keys()) - set(DEFAULT_KEYBINDINGS.keys())
        self.assertIn("edit.degap_sequences", unassigned)
        self.assertIn("tool.muscle", unassigned)
        self.assertEqual(detect_shortcut_conflicts(DEFAULT_KEYBINDINGS), {})

        # Custom shortcut on unassigned action and explicitly cleared default shortcut both persist
        prefs = UserPreferences.from_dict(
            {
                "keybindings": {
                    "edit.degap_sequences": "<Control-Shift-D>",
                    "file.open": "",
                }
            }
        )
        self.assertEqual(prefs.keybindings["edit.degap_sequences"], "<Control-Shift-D>")
        self.assertEqual(prefs.keybindings["file.open"], "")

    def test_source_wiring_open_new_window_shift_click_and_grouped_tree(self) -> None:
        repo_root = Path(__file__).resolve().parents[1]
        mw_src = (repo_root / "src/pybioedit/ui_qt/main_window.py").read_text(encoding="utf-8")
        ac_src = (repo_root / "src/pybioedit/ui_qt/alignment_canvas.py").read_text(encoding="utf-8")
        pd_src = (repo_root / "src/pybioedit/ui_qt/preferences_dialog.py").read_text(encoding="utf-8")

        self.assertIn("win = QtMainWindow(records=recs, current_file=path, preferences=self.preferences)", mw_src)
        self.assertIn("self._refresh_shortcuts()", mw_src)
        self.assertIn("Degap Selected Sequence(s)", mw_src)
        self.assertIn("if mods & Qt.KeyboardModifier.ShiftModifier:", ac_src)
        self.assertIn("self.controller.block_selection = (anchor[0], anchor[1], row, col)", ac_src)
        self.assertIn("QTreeWidget", pd_src)
        self.assertIn("ACTION_GROUPS", pd_src)
        self.assertIn("_filter_shortcut_tree", pd_src)


if __name__ == "__main__":
    unittest.main()
