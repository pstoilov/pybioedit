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

        self.assertIn("self.open_records_or_reuse(recs, current_file=path", mw_src)
        self.assertIn("self._refresh_shortcuts()", mw_src)
        self.assertIn("Degap Selected Sequence(s)", mw_src)
        self.assertIn("if mods & Qt.KeyboardModifier.ShiftModifier:", ac_src)
        self.assertIn("self.controller.block_selection = (r0, r1, c0, c1)", ac_src)
        self.assertIn("QTreeWidget", pd_src)
        self.assertIn("ACTION_GROUPS", pd_src)
        self.assertIn("_filter_shortcut_tree", pd_src)

    def test_shift_click_selection_main_window_and_primer3_when_pyside6_installed(self) -> None:
        import importlib.util

        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")

        from PySide6.QtCore import QEvent, QPointF, Qt
        from PySide6.QtGui import QFont, QMouseEvent
        from PySide6.QtWidgets import QApplication
        from pybioedit.config.preferences import UserPreferences
        from pybioedit.controllers import AlignmentController
        from pybioedit.models import SequenceRecord
        from pybioedit.ui_qt.alignment_canvas import QtAlignmentCanvas
        from pybioedit.ui_qt.primer3_dialog import _QtReadOnlySequenceSelector

        _app = QApplication.instance() or QApplication([])

        # 1. Main window alignment canvas Shift+Click:
        #    Row 0 has internal gaps, Row 1 is shorter (no bases in cols 4..9), Row 2 has gaps.
        recs = [
            SequenceRecord.from_str("S1", "ATG--CTAGCTA"),
            SequenceRecord.from_str("S2_short", "ATG"),
            SequenceRecord.from_str("S3", "CCG--TTAGCTA"),
        ]
        ctrl = AlignmentController(recs)
        canvas = QtAlignmentCanvas(ctrl, UserPreferences())
        canvas.resize(700, 300)

        seq_font = QFont(canvas.preferences.font_family, canvas.font_size, QFont.Weight.Bold)
        eff_w = canvas._effective_cell_w(seq_font)
        eff_h = canvas._effective_cell_h(seq_font)

        def _click(row: int, col: int, mods: Qt.KeyboardModifier = Qt.KeyboardModifier.NoModifier) -> None:
            pt = QPointF(
                canvas.name_col_w + (col + 0.5) * eff_w,
                canvas.header_h + (row + 0.5) * eff_h,
            )
            ev = QMouseEvent(
                QEvent.Type.MouseButtonPress,
                pt,
                pt,
                Qt.MouseButton.LeftButton,
                Qt.MouseButton.LeftButton,
                mods,
            )
            canvas.mousePressEvent(ev)

        # Single-row Shift+Click: Row 0, Col 1 -> Row 0, Col 8 (must NOT select other rows or shift col)
        _click(0, 1)
        _click(0, 8, Qt.KeyboardModifier.ShiftModifier)
        self.assertEqual(ctrl.normalized_block_selection(), (0, 0, 1, 8))
        self.assertEqual(ctrl.selected_rows, {0})
        self.assertEqual(ctrl.extract_fragment_text(), "TG--CTAG")

        # Multi-row Shift+Click: Row 0 Col 4 -> Row 2 Col 9
        # Gaps are included for S1 & S3; S2_short has no bases in cols 4..9 so nothing is selected from it.
        _click(0, 4)
        _click(2, 9, Qt.KeyboardModifier.ShiftModifier)
        self.assertEqual(ctrl.normalized_block_selection(), (0, 2, 4, 9))
        self.assertEqual(ctrl.selected_rows, {0, 2})
        self.assertEqual(ctrl.extract_fragment_text(), "-CTAGC\n-TTAGC")

        # 2. Primer3 sequence window (_QtReadOnlySequenceSelector) Shift+Click
        p3_rec = SequenceRecord.from_str("T1", "ACGT" * 30)
        sel = _QtReadOnlySequenceSelector(p3_rec)
        sel.resize(650, 220)
        sel.grab()  # force paint so _line_rects are populated
        _font, cw, ch, _lh = sel._metrics()
        left_margin = 56.0
        block_gap = 8.0

        def _p3_click(idx: int, mods: Qt.KeyboardModifier = Qt.KeyboardModifier.NoModifier) -> None:
            line_i = idx // sel.RESIDUES_PER_LINE
            off = idx % sel.RESIDUES_PER_LINE
            x = left_margin + off * cw + (off // sel.BLOCK_SIZE) * block_gap + cw * 0.5
            y0, y1, _s, _e = sel._line_rects[line_i]
            y = y0 + min(ch * 0.5, (y1 - y0) * 0.5)
            pt = QPointF(x, y)
            ev = QMouseEvent(
                QEvent.Type.MouseButtonPress,
                pt,
                pt,
                Qt.MouseButton.LeftButton,
                Qt.MouseButton.LeftButton,
                mods,
            )
            sel.mousePressEvent(ev)

        _p3_click(5)
        self.assertEqual(sel.get_selected_1based_range(), (6, 6))
        _p3_click(24, Qt.KeyboardModifier.ShiftModifier)
        self.assertEqual(sel.get_selected_1based_range(), (6, 25))
        # Reverse Shift+Click from the same anchor
        _p3_click(1, Qt.KeyboardModifier.ShiftModifier)
        self.assertEqual(sel.get_selected_1based_range(), (2, 6))

        canvas.close()
        sel.close()


if __name__ == "__main__":
    unittest.main()
