"""Tests for v89 reusable restriction enzyme engine and Qt enzyme selector module."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest

from pybioedit.models import (
    BUILTIN_RESTRICTION_ENZYMES,
    RestrictionEnzyme,
    SequenceRecord,
    compute_digest_fragments,
    deduplicate_enzymes,
    filter_enzymes_by_category,
    get_enzyme_catalog,
    scan_restriction_enzymes,
    search_enzymes,
)


class TestRestrictionEngineAndSelectorV89(unittest.TestCase):
    def test_effective_site_len_excludes_n_only(self) -> None:
        # SfiI: GGCCNNNNNGGCC -> 8 non-N bases (>6)
        sfi = BUILTIN_RESTRICTION_ENZYMES["SfiI"]
        self.assertEqual(sfi.effective_site_len, 8)
        self.assertTrue(sfi.is_degenerate)

        # BglI: GCCNNNNNGGC -> 6 non-N bases
        bgl = BUILTIN_RESTRICTION_ENZYMES["BglI"]
        self.assertEqual(bgl.effective_site_len, 6)

        # AvaII: GGWCC -> 5 non-N bases (W is partial ambiguity, counted)
        ava2 = BUILTIN_RESTRICTION_ENZYMES["AvaII"]
        self.assertEqual(ava2.effective_site_len, 5)
        self.assertTrue(ava2.is_degenerate)

        # DdeI: CTNAG -> 4 non-N bases (N excluded)
        dde = BUILTIN_RESTRICTION_ENZYMES["DdeI"]
        self.assertEqual(dde.effective_site_len, 4)

    def test_isoschizomer_deduplication_prefers_commercial_and_keeps_neoschizomers(self) -> None:
        custom = {
            "NonCommX": RestrictionEnzyme("NonCommX", "GAATTC", 1, 5, commercial=False),
            "EcoRI": RestrictionEnzyme("EcoRI", "GAATTC", 1, 5, commercial=True),
            "SmaI": RestrictionEnzyme("SmaI", "CCCGGG", 3, 3, commercial=True),
            "XmaI": RestrictionEnzyme("XmaI", "CCCGGG", 1, 5, commercial=True),
        }
        dedup = deduplicate_enzymes(custom)
        self.assertIn("EcoRI", dedup)
        self.assertNotIn("NonCommX", dedup)
        self.assertIn("NonCommX", dedup["EcoRI"].isoschizomers)
        # Neoschizomers (different cut positions) must both remain
        self.assertIn("SmaI", dedup)
        self.assertIn("XmaI", dedup)

        # Built-in catalog deduplication prefers commercial prototypes (e.g., BsmBI over Esp3I, BstBI over AsuII)
        cat = get_enzyme_catalog(deduplicate_isoschizomers=True, use_biopython=False)
        self.assertIn("BsmBI", cat)
        self.assertNotIn("Esp3I", cat)
        self.assertIn("Esp3I", cat["BsmBI"].isoschizomers)
        self.assertIn("BstBI", cat)
        self.assertNotIn("AsuII", cat)

    def test_scan_type_iis_circular_and_categories(self) -> None:
        # Build a circular plasmid containing EcoRI (1x), BamHI (2x), BsaI revcomp (1x), NotI (1x), SfiI (1x)
        # EcoRI wraps across origin: AATTC ... G
        seq = (
            "AATTC"
            + "TTTTTTGGATCCTTTTTT"
            + "TTTTTTGGATCCTTTTTT"
            + "TTTTTTGAGACCTTTTTT"  # revcomp of BsaI (GGTCTC)
            + "TTTTTTGCGGCCGCTTTTTT"  # NotI (8-bp)
            + "TTTTTTGGCCAAAAAGGCCTTTTTT"  # SfiI (8 non-N)
            + "G"
        )
        rec = SequenceRecord.from_str("TestPlasmid", seq, topology="circular")
        scan = scan_restriction_enzymes(rec, deduplicate_isoschizomers=True, use_biopython=False)

        self.assertEqual(scan.cut_counts["EcoRI"], 1)
        self.assertEqual(scan.cut_counts["BamHI"], 2)
        self.assertEqual(scan.cut_counts["BsaI"], 1)
        self.assertEqual(scan.cut_counts["NotI"], 1)
        self.assertEqual(scan.cut_counts["SfiI"], 1)
        self.assertEqual(scan.cut_counts["HindIII"], 0)

        self.assertIn("EcoRI", filter_enzymes_by_category(scan, "unique"))
        self.assertIn("BamHI", filter_enzymes_by_category(scan, "less_than_n", max_cuts=3))
        self.assertNotIn("BamHI", filter_enzymes_by_category(scan, "less_than_n", max_cuts=2))
        self.assertIn("NotI", filter_enzymes_by_category(scan, "large"))
        self.assertIn("SfiI", filter_enzymes_by_category(scan, "large"))
        self.assertIn("EcoRI", filter_enzymes_by_category(scan, "6_base"))
        self.assertIn("BsaI", filter_enzymes_by_category(scan, "type_iis"))
        self.assertIn("SfiI", filter_enzymes_by_category(scan, "degenerate"))
        self.assertIn("HindIII", filter_enzymes_by_category(scan, "non_cutters"))
        self.assertNotIn("EcoRI", filter_enzymes_by_category(scan, "non_cutters"))

    def test_search_by_name_isoschizomer_and_sequence(self) -> None:
        cat = get_enzyme_catalog(deduplicate_isoschizomers=True, use_biopython=False)
        self.assertIn("EcoRI", search_enzymes("ecori", cat))
        self.assertIn("EcoRI", search_enzymes("GAATTC", cat))
        # Searching by isoschizomer name finds its commercial representative
        self.assertIn("BsmBI", search_enzymes("Esp3I", cat))
        # Searching by reverse complement of Type IIS motif (GAGACC -> GGTCTC = BsaI)
        self.assertIn("BsaI", search_enzymes("GAGACC", cat))

    def test_compute_digest_fragments_circular_and_linear(self) -> None:
        seq = ("A" * 100) + "GAATTC" + ("C" * 200) + "GGATCC" + ("T" * 150)
        lin = SequenceRecord.from_str("Lin", seq, topology="linear")
        frags_lin = compute_digest_fragments(lin, ["EcoRI", "BamHI"])
        self.assertEqual(len(frags_lin), 3)
        self.assertEqual(sum(f.length_bp for f in frags_lin), len(seq))

        circ = SequenceRecord.from_str("Circ", seq, topology="circular")
        frags_circ = compute_digest_fragments(circ, ["EcoRI", "BamHI"])
        self.assertEqual(len(frags_circ), 2)
        self.assertEqual(sum(f.length_bp for f in frags_circ), len(seq))

    def test_qt_enzyme_selector_module_and_live_instantiation(self) -> None:
        sel_path = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt" / "enzyme_selector.py"
        tree = ast.parse(sel_path.read_text(encoding="utf-8"), filename="enzyme_selector.py")
        classes = {n.name for n in ast.walk(tree) if isinstance(n, ast.ClassDef)}
        self.assertIn("QtEnzymeSelectorWidget", classes)
        self.assertIn("QtEnzymeSelectorDialog", classes)

        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")

        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.enzyme_selector import QtEnzymeSelectorDialog

        app = QApplication.instance() or QApplication([])
        rec = SequenceRecord.from_str("Plasmid1", "AAAAAGAATTCAAAAAGGATCCAAAAAGGTCTCAAAAA", topology="circular")
        dlg = QtEnzymeSelectorDialog(rec)
        self.assertTrue(dlg.deduplicate_isoschizomers)
        self.assertIn("EcoRI", dlg.selected_cutting)
        dlg.selector.add_category("non_cutters")
        self.assertIn("HindIII", dlg.selected_non_cutting)
        dlg.selector.remove_category("non_cutters")
        self.assertEqual(len(dlg.selected_non_cutting), 0)
        dlg.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
