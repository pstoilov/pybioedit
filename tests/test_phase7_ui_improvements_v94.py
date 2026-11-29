"""Tests for v94 Plasmid Map per-enzyme checkboxes and Enzyme Selector category filtering/sorting."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

from pybioedit.models import (
    ENZYME_CATEGORY_LABELS,
    SequenceRecord,
    filter_enzymes_by_category,
    scan_restriction_enzymes,
)


class TestUiImprovementsV94(unittest.TestCase):
    def test_all_category_returns_entire_catalog(self) -> None:
        self.assertIn("all", ENZYME_CATEGORY_LABELS)
        rec = SequenceRecord.from_str("pTest", "AAAAAGAATTCAAAAAGGATCCAAAAA", topology="circular")
        scan = scan_restriction_enzymes(rec, deduplicate_isoschizomers=True, use_biopython=False)
        all_names = filter_enzymes_by_category(scan, "all")
        self.assertEqual(set(all_names), set(scan.enzymes.keys()))

    def test_source_wiring_for_sorting_filtering_and_map_checkboxes(self) -> None:
        qt_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt"
        es_src = (qt_dir / "enzyme_selector.py").read_text(encoding="utf-8")
        self.assertIn("setSortingEnabled(True)", es_src)
        self.assertNotIn('"Placement"', es_src)
        self.assertIn('"all",', es_src)

        pm_src = (qt_dir / "plasmid_map_window.py").read_text(encoding="utf-8")
        self.assertIn("map_visible_enzymes", pm_src)
        self.assertIn('"On Map"', pm_src)
        self.assertIn("def _on_enzyme_table_item_changed", pm_src)

    def test_live_enzyme_selector_and_plasmid_map_checkboxes_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.enzyme_selector import QtEnzymeSelectorDialog
        from pybioedit.ui_qt.plasmid_map_window import QtPlasmidMapWindow

        app = QApplication.instance() or QApplication([])
        rec = SequenceRecord.from_str("pTest", "AAAAAGAATTCAAAAAGGATCCAAAAAGGTCTCAAAAA", topology="circular")

        # Enzyme selector: 3 columns in selected table, sorting enabled, category filter works
        dlg = QtEnzymeSelectorDialog(rec)
        self.assertEqual(dlg.selector.sel_table.columnCount(), 3)
        self.assertTrue(dlg.selector.avail_table.isSortingEnabled())
        self.assertTrue(dlg.selector.sel_table.isSortingEnabled())
        all_rows = dlg.selector.avail_table.rowCount()
        idx_unique = dlg.selector.cat_cb.findData("unique")
        dlg.selector.cat_cb.setCurrentIndex(idx_unique)
        unique_rows = dlg.selector.avail_table.rowCount()
        self.assertLess(unique_rows, all_rows)
        dlg.close()

        # Plasmid map: unchecking an enzyme hides it from canvas.sites
        win = QtPlasmidMapWindow(rec)
        self.assertEqual(win.enz_table.columnCount(), 6)
        self.assertGreater(win.enz_table.rowCount(), 0)
        first_enz = win.enz_table.item(0, 1).text()
        self.assertIn(first_enz, {s.enzyme for s in win.canvas.sites})
        win.enz_table.item(0, 0).setCheckState(Qt.CheckState.Unchecked)
        self.assertNotIn(first_enz, {s.enzyme for s in win.canvas.sites})
        win.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
