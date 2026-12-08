"""Unit tests for Patch B: Binned Identity gradient, Livingstone & Barton conservation, and Zappo/Taylor schemes."""

from __future__ import annotations

import unittest
from pathlib import Path

from pybioedit.config.preferences import UserPreferences
from pybioedit.config.themes import AA_COLOR_SCHEMES
from pybioedit.models import (
    SequenceRecord,
    compute_conservation_scores,
    identity_gradient_bin,
)

STANDARD_AAS = "ACDEFGHIKLMNPQRSTVWY"


class TestUiPatchB(unittest.TestCase):
    def test_zappo_and_taylor_schemes_present_and_complete(self) -> None:
        for scheme_name in ("Zappo", "Taylor"):
            self.assertIn(scheme_name, AA_COLOR_SCHEMES)
            scheme = AA_COLOR_SCHEMES[scheme_name]
            for aa in STANDARD_AAS:
                self.assertIn(aa, scheme, f"{aa} missing from {scheme_name}")
                bg, fg = scheme[aa]
                self.assertTrue(bg.startswith("#") and len(bg) == 7)
                self.assertTrue(fg.startswith("#") and len(fg) == 7)

        # Preferences should accept Zappo, Taylor, and Conservation shade mode
        prefs = UserPreferences.from_dict(
            {"aa_scheme": "Zappo", "default_shade_mode": "Conservation"}
        )
        self.assertEqual(prefs.aa_scheme, "Zappo")
        self.assertEqual(prefs.default_shade_mode, "Conservation")

    def test_identity_gradient_bin_mapping(self) -> None:
        # Below threshold -> -1
        self.assertEqual(identity_gradient_bin(0.49, 0.50), -1)
        # At threshold -> lowest bin 0
        self.assertEqual(identity_gradient_bin(0.50, 0.50), 0)
        # Mid-range progression across 4 bins over [0.50, 1.00]
        self.assertEqual(identity_gradient_bin(0.65, 0.50), 1)
        self.assertEqual(identity_gradient_bin(0.80, 0.50), 2)
        # 100% identity -> top bin 3
        self.assertEqual(identity_gradient_bin(1.00, 0.50), 3)
        self.assertEqual(identity_gradient_bin(1.00, 1.00), 3)

    def test_livingstone_barton_conservation_scores(self) -> None:
        # Col 0: A/A/A -> identical, no gaps -> 11
        # Col 1: I/L/I -> both Hydrophobic+Aliphatic (all 10 properties conserved) -> 10
        # Col 2: A/A/- -> identical non-gap with gap -> 10
        # Col 3: D/K/W -> diverse properties -> lower score (< 10)
        # Col 4: -/-/- -> all gaps -> 0
        recs = [
            SequenceRecord.from_str("S1", "AIAD-", molecule_type="AA"),
            SequenceRecord.from_str("S2", "ALAK-", molecule_type="AA"),
            SequenceRecord.from_str("S3", "AI-W-", molecule_type="AA"),
        ]
        scores = compute_conservation_scores(recs)
        self.assertEqual(len(scores), 5)
        self.assertEqual(scores[0], 11)
        self.assertEqual(scores[1], 10)
        self.assertEqual(scores[2], 10)
        self.assertLess(scores[3], 10)
        self.assertGreaterEqual(scores[3], 0)
        self.assertEqual(scores[4], 0)

    def test_canvas_and_ui_wire_conservation_and_binned_identity(self) -> None:
        repo_root = Path(__file__).resolve().parents[1]
        ac_src = (repo_root / "src/pybioedit/ui_qt/alignment_canvas.py").read_text(encoding="utf-8")
        mw_src = (repo_root / "src/pybioedit/ui_qt/main_window.py").read_text(encoding="utf-8")
        pd_src = (repo_root / "src/pybioedit/ui_qt/preferences_dialog.py").read_text(encoding="utf-8")

        self.assertIn("identity_gradient_bin(", ac_src)
        self.assertIn("compute_conservation_scores(", ac_src)
        self.assertIn('elif shade_mode == "Conservation":', ac_src)
        self.assertIn('"Conservation"', mw_src)
        self.assertIn('"Conservation"', pd_src)


if __name__ == "__main__":
    unittest.main()
