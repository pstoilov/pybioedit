"""Tests for v110 non-modal Primer3 parameter window and single-oligo + pair/triple statistics."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

from pybioedit.tools.primer3_config import (
    Primer3Config,
    extract_primer3_stats,
)


class TestPrimer3NonModalAndStatsV110(unittest.TestCase):
    def test_extract_primer3_stats_single_oligo_and_triple_combination(self) -> None:
        mock_res = {
            "PRIMER_LEFT_EXPLAIN": "considered 120, ok 45",
            "PRIMER_RIGHT_EXPLAIN": "considered 115, ok 40",
            "PRIMER_INTERNAL_EXPLAIN": "considered 90, ok 30",
            "PRIMER_PAIR_EXPLAIN": "considered 50, ok 5",
            "PRIMER_LEFT_0": (10, 20),
            "PRIMER_LEFT_0_SEQUENCE": "ATGGTGCATCTGACTCCTGA",
            "PRIMER_LEFT_0_TM": 60.2,
            "PRIMER_LEFT_0_GC_PERCENT": 50.0,
            "PRIMER_LEFT_0_PENALTY": 0.25,
            "PRIMER_LEFT_0_SELF_ANY_TH": 4.1,
            "PRIMER_LEFT_0_SELF_END_TH": 1.2,
            "PRIMER_LEFT_0_HAIRPIN_TH": 0.0,
            "PRIMER_LEFT_0_END_STABILITY": 3.8,
            "PRIMER_RIGHT_0": (140, 20),
            "PRIMER_RIGHT_0_SEQUENCE": "TCACCACCAACTTCATCCAC",
            "PRIMER_RIGHT_0_TM": 59.6,
            "PRIMER_RIGHT_0_GC_PERCENT": 50.0,
            "PRIMER_RIGHT_0_PENALTY": 0.40,
            "PRIMER_RIGHT_0_SELF_ANY_TH": 3.5,
            "PRIMER_RIGHT_0_SELF_END_TH": 0.8,
            "PRIMER_RIGHT_0_HAIRPIN_TH": 12.4,
            "PRIMER_RIGHT_0_END_STABILITY": 4.1,
            "PRIMER_INTERNAL_0": (55, 22),
            "PRIMER_INTERNAL_0_SEQUENCE": "TGCCCTGTGGGGCAAGGTGAAC",
            "PRIMER_INTERNAL_0_TM": 67.9,
            "PRIMER_INTERNAL_0_GC_PERCENT": 63.6,
            "PRIMER_INTERNAL_0_PENALTY": 0.55,
            "PRIMER_INTERNAL_0_SELF_ANY_TH": 2.0,
            "PRIMER_INTERNAL_0_SELF_END_TH": 0.0,
            "PRIMER_INTERNAL_0_HAIRPIN_TH": 0.0,
            "PRIMER_PAIR_0_PRODUCT_SIZE": 131,
            "PRIMER_PAIR_0_PRODUCT_TM": 82.4,
            "PRIMER_PAIR_0_PENALTY": 0.65,
            "PRIMER_PAIR_0_COMPL_ANY_TH": 5.3,
            "PRIMER_PAIR_0_COMPL_END_TH": 1.9,
        }
        cfg = Primer3Config(left_5prime_overhang="GAATTC")
        stats = extract_primer3_stats(mock_res, num_return=2, cfg=cfg)
        self.assertTrue(stats.is_thermodynamic)
        self.assertEqual(len(stats.sets), 1)
        self.assertIn("ok 5", stats.pair_explain)

        s1 = stats.sets[0]
        self.assertEqual(s1.set_num, 1)
        self.assertIsNotNone(s1.left)
        self.assertIsNotNone(s1.right)
        self.assertIsNotNone(s1.internal)
        self.assertEqual(s1.left.span, "11..30")
        self.assertEqual(s1.left.length, 20)
        self.assertTrue(s1.left.sequence.startswith("GAATTC["))
        self.assertAlmostEqual(s1.left.self_any, 4.1)
        self.assertAlmostEqual(s1.right.hairpin, 12.4)
        self.assertAlmostEqual(s1.internal.tm, 67.9)
        self.assertEqual(s1.product_size, 131)
        self.assertAlmostEqual(s1.product_tm, 82.4)
        self.assertAlmostEqual(s1.tm_diff, 0.6, places=3)
        self.assertAlmostEqual(s1.probe_tm_delta, 67.9 - 59.9, places=3)
        self.assertAlmostEqual(s1.triple_penalty, 0.65 + 0.55, places=3)
        self.assertAlmostEqual(s1.compl_any, 5.3)
        self.assertAlmostEqual(s1.compl_end, 1.9)

    def test_source_wiring_nonmodal_primer3_and_stats_panel(self) -> None:
        root = Path(__file__).resolve().parents[1]
        p3d_src = (root / "src" / "pybioedit" / "ui_qt" / "primer3_dialog.py").read_text(encoding="utf-8")
        self.assertIn("design_requested = Signal(object)", p3d_src)
        self.assertIn("if self._on_design is not None:", p3d_src)

        mw_src = (root / "src" / "pybioedit" / "ui_qt" / "main_window.py").read_text(encoding="utf-8")
        self.assertIn("on_design=_run_primer3_job", mw_src)
        self.assertIn("dlg.show()", mw_src)

        td_src = (root / "src" / "pybioedit" / "ui_qt" / "tool_dialogs.py").read_text(encoding="utf-8")
        self.assertIn("def _update_primer3_stats_panel", td_src)
        self.assertIn("self.oligo_stats_table", td_src)
        self.assertIn("Triple (Pair + Probe) Stats", td_src)

    def test_live_qt_primer3_stays_open_on_submit_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.models import SequenceRecord
        from pybioedit.ui_qt.primer3_dialog import QtPrimer3Dialog

        app = QApplication.instance() or QApplication([])
        rec = SequenceRecord.from_str("Template", "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCT" * 3)
        submitted = []
        dlg = QtPrimer3Dialog(records=[rec], on_design=lambda sp: submitted.append(sp))
        dlg.show()
        dlg._on_submit()
        self.assertEqual(len(submitted), 1)
        self.assertTrue(dlg.isVisible())
        dlg.close()
        self.assertIsNotNone(app)


    def test_primer3_coordinates_no_plus1_shift_for_fbi_0_and_1(self) -> None:
        from pybioedit.tools.primer3_config import (
            default_primer_name,
            extract_primers_from_primer3_dict,
            format_intervals_for_primer3,
        )

        # Default Primer3Config uses primer_first_base_index == 0
        cfg0 = Primer3Config()
        self.assertEqual(cfg0.primer_first_base_index, 0)
        self.assertEqual(format_intervals_for_primer3([(10, 30)], 200, first_base_index=0), "9,21")
        self.assertEqual(format_intervals_for_primer3([(10, 30)], 200, first_base_index=1), "10,21")

        # 0-based Primer3 output: Fwd at 0-based index 0 (len 20) -> 1..20; Rev end at 0-based index 99 (len 20) -> 81..100
        res0 = {
            "PRIMER_LEFT_0": (0, 20),
            "PRIMER_RIGHT_0": (99, 20),
            "PRIMER_INTERNAL_0": (40, 22),
            "PRIMER_LEFT_0_SEQUENCE": "A" * 20,
            "PRIMER_RIGHT_0_SEQUENCE": "T" * 20,
            "PRIMER_INTERNAL_0_SEQUENCE": "C" * 22,
            "PRIMER_LEFT_0_TM": 60.0,
            "PRIMER_RIGHT_0_TM": 60.0,
            "PRIMER_INTERNAL_0_TM": 66.0,
            "PRIMER_PAIR_0_PRODUCT_SIZE": 100,
        }
        anns0, rows0 = extract_primers_from_primer3_dict(res0, "MyLongSequenceName", num_return=1, cfg=cfg0)
        st0 = extract_primer3_stats(res0, num_return=1, cfg=cfg0)
        self.assertEqual(rows0[0][1], "1..20")
        self.assertEqual(rows0[0][5], "81..100")
        self.assertEqual(rows0[0][9], "41..62")
        self.assertEqual(st0.sets[0].left.span, "1..20")
        self.assertEqual(st0.sets[0].right.span, "81..100")
        self.assertEqual(st0.sets[0].internal.span, "41..62")

        # 1-based Primer3 output (PRIMER_FIRST_BASE_INDEX=1): Fwd at (1, 20) -> 1..20; Rev at (100, 20) -> 81..100
        cfg1 = Primer3Config(primer_first_base_index=1)
        res1 = dict(res0)
        res1["PRIMER_LEFT_0"] = (1, 20)
        res1["PRIMER_RIGHT_0"] = (100, 20)
        res1["PRIMER_INTERNAL_0"] = (41, 22)
        anns1, rows1 = extract_primers_from_primer3_dict(res1, "MyLongSequenceName", num_return=1, cfg=cfg1)
        st1 = extract_primer3_stats(res1, num_return=1, cfg=cfg1)
        self.assertEqual(rows1[0][1], "1..20")
        self.assertEqual(rows1[0][5], "81..100")
        self.assertEqual(rows1[0][9], "41..62")
        self.assertEqual(st1.sets[0].left.span, "1..20")
        self.assertEqual(st1.sets[0].right.span, "81..100")
        self.assertEqual(st1.sets[0].internal.span, "41..62")

        # Default naming convention: <seq8>_P<n>_F / R / Probe
        self.assertEqual(default_primer_name("MyLongSequenceName", 1, "F"), "MyLongSe_P1_F")
        self.assertEqual(default_primer_name("MyLongSequenceName", 2, "R"), "MyLongSe_P2_R")
        self.assertEqual(default_primer_name("pUC18", 1, "F"), "pUC18_P1_F")
        self.assertEqual(anns0[0].name, "MyLongSe_P1_F")
        self.assertEqual(anns0[1].name, "MyLongSe_P1_R")
        self.assertEqual(anns0[2].name, "MyLongSe_P1_Probe")

        # Verify editable primer name UI wiring in tool_dialogs.py
        root = Path(__file__).resolve().parents[1]
        td_src = (root / "src" / "pybioedit" / "ui_qt" / "tool_dialogs.py").read_text(encoding="utf-8")
        self.assertIn("from ..tools.primer3_config import default_primer_name", td_src)
        self.assertIn("def get_primer_name", td_src)
        self.assertIn("self.fwd_name_ed = QLineEdit", td_src)
        self.assertIn("self.rev_name_ed = QLineEdit", td_src)
        self.assertIn("def _on_primer_name_edited", td_src)

    def test_primer3_bindings_import_and_namespace_package_guard_v116(self) -> None:
        import sys
        import types
        from unittest import mock

        from pybioedit.models import SequenceRecord
        from pybioedit.tools.base import ToolJobSpec
        from pybioedit.tools import primer3_tool

        # Source checks: explicit primer3.bindings spec & import
        root = Path(__file__).resolve().parents[1]
        p3t_src = (root / "src" / "pybioedit" / "tools" / "primer3_tool.py").read_text(encoding="utf-8")
        self.assertIn('find_spec("primer3.bindings")', p3t_src)
        self.assertIn("import primer3.bindings as primer3_bindings", p3t_src)
        self.assertIn("primer3_bindings.design_primers(seq_args, global_args)", p3t_src)

        # Namespace-only / missing bindings must report False cleanly without raising
        with mock.patch("importlib.util.find_spec", return_value=None):
            self.assertFalse(primer3_tool._has_primer3_bindings())
        with mock.patch("importlib.util.find_spec", side_effect=ModuleNotFoundError("primer3")):
            self.assertFalse(primer3_tool._has_primer3_bindings())

        # _run_via_python_bindings must import primer3.bindings directly (not assume primer3.bindings attr)
        fake_pkg = types.ModuleType("primer3")
        fake_pkg.__path__ = []  # namespace/package without pre-attached .bindings attribute
        fake_bindings = types.ModuleType("primer3.bindings")
        called: list[tuple[dict, dict]] = []

        def _fake_design(seq_args, global_args):
            called.append((seq_args, global_args))
            return {
                "PRIMER_LEFT_0": (0, 20),
                "PRIMER_RIGHT_0": (59, 20),
                "PRIMER_LEFT_0_SEQUENCE": "ATGGTGCATCTGACTCCTGA",
                "PRIMER_RIGHT_0_SEQUENCE": "TCACCACCAACTTCATCCAC",
                "PRIMER_LEFT_0_TM": 60.0,
                "PRIMER_RIGHT_0_TM": 60.0,
                "PRIMER_LEFT_0_GC_PERCENT": 50.0,
                "PRIMER_RIGHT_0_GC_PERCENT": 50.0,
                "PRIMER_PAIR_0_PRODUCT_SIZE": 60,
            }

        fake_bindings.design_primers = _fake_design
        rec = SequenceRecord.from_str("Template", "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAAC")
        spec = ToolJobSpec(tool_id="primer3_core", records=[rec])

        with mock.patch.dict(sys.modules, {"primer3": fake_pkg, "primer3.bindings": fake_bindings}):
            res = primer3_tool.Primer3Tool()._run_via_python_bindings(spec)

        self.assertTrue(res.success)
        self.assertEqual(len(called), 1)
        self.assertEqual(len(res.tabular_rows), 1)

if __name__ == "__main__":
    unittest.main()
