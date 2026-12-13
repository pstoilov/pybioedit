"""Tests for Patch 1: inline rename, unsaved close prompt, reading-frame contrast, and BLAST/UCSC UI retirement."""

from __future__ import annotations

import unittest
from pathlib import Path

from pybioedit.config.keybindings import ACTION_GROUPS, ACTION_LABELS
from pybioedit.config.themes import AA_COLOR_SCHEMES
from pybioedit.controllers import AlignmentController, SequenceEditorController
from pybioedit.models import SequenceRecord
from pybioedit.tools import create_default_tool_registry

REPO_ROOT = Path(__file__).resolve().parents[1]


class TestPatch1FixesAndRetire(unittest.TestCase):
    def test_alignment_and_seq_editor_dirty_tracking(self) -> None:
        rec = SequenceRecord.from_str("Seq1", "ACGTACGT")
        ac = AlignmentController([rec])
        self.assertFalse(ac.is_dirty)
        ac.push_undo()
        self.assertTrue(ac.is_dirty)
        ac.mark_clean()
        self.assertFalse(ac.is_dirty)
        ac.undo()
        self.assertTrue(ac.is_dirty)

        sec = SequenceEditorController(rec)
        self.assertFalse(sec.is_dirty)
        sec.push_undo()
        self.assertTrue(sec.is_dirty)
        sec.mark_clean()
        self.assertFalse(sec.is_dirty)

    def test_reading_frame_aa_contrast_never_invisible_on_light_or_dark_canvas(self) -> None:
        src = (REPO_ROOT / "src/pybioedit/ui_qt/seq_editor_window.py").read_text(encoding="utf-8")
        ns: dict = {}
        start = src.index("def _hex_luminance(")
        end = src.index("class _QtSeqEditorCanvas(")
        exec(src[start:end], ns)
        choose = ns["_choose_contrast_aa_hex"]
        lum = ns["_hex_luminance"]

        for scheme_name, palette in AA_COLOR_SCHEMES.items():
            for canvas_bg in ("#ffffff", "#1e1e1e"):
                c_lum = lum(canvas_bg)
                for aa, (bg_hex, fg_hex) in palette.items():
                    picked = choose(bg_hex, fg_hex, canvas_bg)
                    self.assertGreaterEqual(
                        abs(lum(picked) - c_lum),
                        0.28,
                        f"Low contrast for AA '{aa}' in '{scheme_name}' on {canvas_bg}: picked {picked}",
                    )

    def test_online_blast_and_ucsc_retired_from_ui_but_kept_in_registry(self) -> None:
        self.assertNotIn("tool.ncbi_blast", ACTION_LABELS)
        self.assertNotIn("tool.ucsc", ACTION_LABELS)
        grouped = {aid for _g, ids in ACTION_GROUPS for aid in ids}
        self.assertNotIn("tool.ncbi_blast", grouped)
        self.assertNotIn("tool.ucsc", grouped)

        # Backends remain registered for the browser connector
        reg = create_default_tool_registry()
        self.assertIsNotNone(reg.get("ncbi_blast"))
        self.assertIsNotNone(reg.get("ucsc_api"))

        mw_src = (REPO_ROOT / "src/pybioedit/ui_qt/main_window.py").read_text(encoding="utf-8")
        self.assertNotIn('self._make_action("tool.blast"', mw_src)
        self.assertNotIn('self._make_action("tool.ucsc"', mw_src)
        self.assertIn("def closeEvent(", mw_src)
        self.assertIn("begin_inline_rename", mw_src)

        ac_src = (REPO_ROOT / "src/pybioedit/ui_qt/alignment_canvas.py").read_text(encoding="utf-8")
        self.assertIn("def begin_inline_rename(", ac_src)
        self.assertIn("sequence_renamed = Signal(int, str)", ac_src)


if __name__ == "__main__":
    unittest.main()
