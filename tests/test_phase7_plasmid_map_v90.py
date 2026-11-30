"""Tests for v90 Plasmid Map non-overlapping labels, feature/enzyme tables, and per-feature selection."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest

from pybioedit.io import render_plasmid_map_svg
from pybioedit.models import (
    SequenceAnnotation,
    SequenceRecord,
    build_circular_map_layout,
    build_linear_map_layout,
    scan_restriction_enzymes,
)


class TestPlasmidMapExpansionV90(unittest.TestCase):
    def _clustered_plasmid(self) -> SequenceRecord:
        # 200 bp plasmid with 6 tightly clustered features + multiple clustered restriction sites
        seq = (
            "AAAAAGAATTCGGATCCAAGCTTCTCGAGTCTAGAACTAGT"
            + ("C" * 80)
            + "GCGGCCGCGGTCTCGATATC"
            + ("T" * 59)
        )
        rec = SequenceRecord.from_str("pClusterTest", seq, topology="circular")
        for i in range(6):
            rec.annotations.append(
                SequenceAnnotation(
                    label=f"Feat_{i + 1}",
                    name=f"Feat_{i + 1}",
                    start=5 + i * 4,
                    end=18 + i * 4,
                    strand="+",
                    category="CDS" if i % 2 == 0 else "Promoter",
                )
            )
        return rec

    def test_circular_unified_rail_prevents_feature_and_enzyme_label_overlap(self) -> None:
        rec = self._clustered_plasmid()
        scan = scan_restriction_enzymes(rec, deduplicate_isoschizomers=True, use_biopython=False)
        sites = [
            st
            for name in ("EcoRI", "BamHI", "HindIII", "XhoI", "XbaI", "SpeI")
            for st in scan.sites_by_enzyme.get(name, [])
        ]
        layout = build_circular_map_layout(rec, width=920.0, height=660.0, sites=sites)

        # Every label on the same side ("w" or "e") — features AND enzymes combined — must be separated by >= 14.5 px
        for side in ("w", "e"):
            ys = sorted(
                [f.label_y for f in layout.features if f.label_anchor == side]
                + [t.label_y for t in layout.enzyme_ticks if t.label_anchor == side]
            )
            for i in range(1, len(ys)):
                self.assertGreaterEqual(
                    ys[i] - ys[i - 1],
                    14.5,
                    f"Overlapping circular labels on side '{side}': {ys}",
                )

    def test_linear_label_packing_prevents_horizontal_overlap(self) -> None:
        rec = self._clustered_plasmid()
        scan = scan_restriction_enzymes(rec, deduplicate_isoschizomers=True, use_biopython=False)
        sites = [
            st
            for name in ("EcoRI", "BamHI", "HindIII", "XhoI", "XbaI", "SpeI")
            for st in scan.sites_by_enzyme.get(name, [])
        ]
        lin = build_linear_map_layout(rec, width=920.0, height=480.0, sites=sites)
        # Clustered features should be spread across multiple distinct label_y rows
        feat_ys = {round(b.label_y, 1) for b in lin.features}
        self.assertGreater(len(feat_ys), 1)
        enz_ys = {round(t.label_y, 1) for t in lin.enzyme_ticks}
        self.assertGreater(len(enz_ys), 1)

    def test_independent_map_and_table_feature_selection_and_non_cutters_in_svg(self) -> None:
        rec = self._clustered_plasmid()
        # Show only Feat_1 (index 0) on map, but Feat_2 & Feat_3 (indices 1, 2) in table + non-cutters
        svg = render_plasmid_map_svg(
            rec,
            map_mode="circular",
            visible_feature_indices={0},
            table_feature_indices={1, 2},
            selected_sites=[],
            non_cutting_enzymes=["PacI", "PmeI"],
            include_feature_table=True,
        )
        self.assertIn("Feat_1", svg)
        self.assertIn("Feat_2", svg)
        self.assertIn("Feat_3", svg)
        self.assertNotIn("Feat_6", svg)
        self.assertIn("Non-Cutting Enzymes (0 cuts): 2", svg)
        self.assertIn("PacI, PmeI", svg)
        self.assertIn("<polyline ", svg)

    def test_qt_plasmid_map_window_integration_and_live_ui(self) -> None:
        pm_path = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt" / "plasmid_map_window.py"
        src = pm_path.read_text(encoding="utf-8")
        tree = ast.parse(src, filename="plasmid_map_window.py")
        classes = {n.name for n in ast.walk(tree) if isinstance(n, ast.ClassDef)}
        self.assertIn("QtMapFeatureSelectionDialog", classes)
        self.assertIn("QtPlasmidMapWindow", classes)
        self.assertIn("QtEnzymeSelectorDialog", src)

        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")

        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.plasmid_map_window import QtMapFeatureSelectionDialog, QtPlasmidMapWindow

        app = QApplication.instance() or QApplication([])
        rec = self._clustered_plasmid()
        win = QtPlasmidMapWindow(rec)
        self.assertEqual(win.feat_table.rowCount(), 6)
        win.selected_enzymes.add("PacI")  # non-cutter
        win._apply_selections()
        self.assertIn("PacI", win.non_cutters_box.toPlainText())
        self.assertFalse(win.non_cutters_box.isHidden())

        fdlg = QtMapFeatureSelectionDialog(rec, win.map_visible_features, win.table_visible_features)
        self.assertEqual(fdlg.table.rowCount(), 6)
        fdlg.close()
        win.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
