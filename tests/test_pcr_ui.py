"""Tests for Virtual PCR UI wiring, shortcuts, primer text parsing, and live Qt workflows."""

from __future__ import annotations

import ast
import importlib.util
import unittest
from pathlib import Path

from pybioedit.config.keybindings import (
    ACTION_GROUPS,
    ACTION_LABELS,
    DEFAULT_KEYBINDINGS,
    detect_shortcut_conflicts,
)
from pybioedit.models import (
    Primer,
    SequenceAnnotation,
    SequenceRecord,
    clean_dna_sequence,
    reverse_complement,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


def _load_parse_primers_text():
    """Load parse_primers_text without requiring PySide6 at import time."""
    if importlib.util.find_spec("PySide6") is not None:
        from pybioedit.ui_qt.pcr_window import parse_primers_text
        return parse_primers_text

    src_path = REPO_ROOT / "src" / "pybioedit" / "ui_qt" / "pcr_window.py"
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    func_node = next(
        n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "parse_primers_text"
    )
    ns = {"Primer": Primer, "clean_dna_sequence": clean_dna_sequence}
    exec(compile(ast.Module(body=[func_node], type_ignores=[]), str(src_path), "exec"), ns)
    return ns["parse_primers_text"]


class TestPcrUiAndWiring(unittest.TestCase):
    def test_virtual_pcr_keybinding_registered_without_conflicts(self) -> None:
        grouped_ids = [aid for _grp, ids in ACTION_GROUPS for aid in ids]
        self.assertIn("tool.virtual_pcr", ACTION_LABELS)
        self.assertIn("tool.virtual_pcr", grouped_ids)
        self.assertEqual(len(grouped_ids), len(set(grouped_ids)))
        self.assertEqual(set(grouped_ids), set(ACTION_LABELS.keys()))
        self.assertEqual(detect_shortcut_conflicts(DEFAULT_KEYBINDINGS), {})

    def test_source_wiring_in_main_editor_and_plasmid_windows(self) -> None:
        mw_src = (REPO_ROOT / "src/pybioedit/ui_qt/main_window.py").read_text(encoding="utf-8")
        se_src = (REPO_ROOT / "src/pybioedit/ui_qt/seq_editor_window.py").read_text(encoding="utf-8")
        pm_src = (REPO_ROOT / "src/pybioedit/ui_qt/plasmid_map_window.py").read_text(encoding="utf-8")
        pcr_src = (REPO_ROOT / "src/pybioedit/ui_qt/pcr_window.py").read_text(encoding="utf-8")

        self.assertIn('"tool.virtual_pcr"', mw_src)
        self.assertIn("def open_virtual_pcr(", mw_src)
        self.assertIn("def _collect_all_open_window_records(", mw_src)
        self.assertIn("QtVirtualPcrWindow", mw_src)

        self.assertIn("def _open_virtual_pcr(", se_src)
        self.assertIn("Virtual PCR...", se_src)
        self.assertIn("QtVirtualPcrWindow", se_src)

        self.assertIn("def open_virtual_pcr(", pm_src)
        self.assertIn("Virtual PCR...", pm_src)
        self.assertIn("QtVirtualPcrWindow", pm_src)

        self.assertIn("class QtVirtualPcrWindow", pcr_src)
        self.assertIn("PCR_WORKFLOW_MODES", pcr_src)

    def test_parse_primers_text_formats(self) -> None:
        parse_primers_text = _load_parse_primers_text()

        fasta = ">F1 forward\nATGCTAGCTGATCGATGCTA\n>R1\nGATCCACTGGAACCTTCAGG\n"
        p_fa = parse_primers_text(fasta)
        self.assertEqual([(p.name, p.sequence) for p in p_fa], [
            ("F1", "ATGCTAGCTGATCGATGCTA"),
            ("R1", "GATCCACTGGAACCTTCAGG"),
        ])

        delim = "# comment\nF1\tATGCTAGCTGATCGATGCTA\tGAATTC\nR1,GATCCACTGGAACCTTCAGG\n"
        p_del = parse_primers_text(delim)
        self.assertEqual([(p.name, p.sequence, p.tail_5prime) for p in p_del], [
            ("F1", "ATGCTAGCTGATCGATGCTA", "GAATTC"),
            ("R1", "GATCCACTGGAACCTTCAGG", ""),
        ])

        plain = "ATGCTAGCTGATCGATGCTA\nGATCCACTGGAACCTTCAGG\n"
        p_pl = parse_primers_text(plain)
        self.assertEqual([(p.name, p.sequence) for p in p_pl], [
            ("Primer_1", "ATGCTAGCTGATCGATGCTA"),
            ("Primer_2", "GATCCACTGGAACCTTCAGG"),
        ])

    def test_live_qt_virtual_pcr_window_all_five_modes(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")

        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.main_window import QtMainWindow
        from pybioedit.ui_qt.pcr_window import QtVirtualPcrWindow

        _app = QApplication.instance() or QApplication([])

        # 1. Simple PCR with annotated primers + Open Amplicon callback
        f5 = "ATGCTAGCTGATCGATGCTA"
        r5 = "CCTGAAGGTTCCAGTGGATC"
        f3 = "GGAATTCCAGTCGATCCGTA"
        r3 = "TTGCAAGGCTTAGCCTGGAC"
        wt_seq = f5 + ("A" * 100) + r5 + ("C" * 40) + f3 + ("G" * 100) + r3
        flox_seq = f5 + ("A" * 134) + r5 + ("C" * 40) + f3 + ("G" * 104) + r3

        rec_wt = SequenceRecord.from_str(
            "WT",
            wt_seq,
            annotations=[
                SequenceAnnotation(label="F5", start=1, end=20, category="Primer site", strand="+"),
                SequenceAnnotation(label="R5", start=121, end=140, category="Primer site", strand="-"),
                SequenceAnnotation(label="CDS_A", start=30, end=80, category="CDS", strand="+"),
            ],
        )
        rec_flox = SequenceRecord.from_str("Flox", flox_seq)

        opened_batches: list[tuple[list[SequenceRecord], str | None]] = []

        def _capture_open(recs: list[SequenceRecord], title: str | None) -> None:
            opened_batches.append((recs, title))

        win = QtVirtualPcrWindow(
            records=[rec_wt, rec_flox],
            open_window_records=[rec_wt, rec_flox],
            initial_record_idx=0,
            on_open_records=_capture_open,
        )

        # Auto-seeded from WT primer annotations -> 1 ladder + 1 sample lane, 1 amplicon (140 bp)
        self.assertEqual(win.current_workflow_mode(), "simple")
        self.assertEqual([win.left_tabs.tabText(i) for i in range(win.left_tabs.count())], ["Setup", "Parameters"])
        self.assertIsNotNone(win.simple_primers.import_btn.menu())
        win.min_3prime_sb.setValue(15)
        self.assertIn("15 bp", win.param_summary_lbl.text())
        win._reset_default_parameters()
        self.assertIn("12 bp", win.param_summary_lbl.text())
        self.assertEqual(len(win.gel_canvas.lanes), 2)
        self.assertEqual(win.amplicon_table.rowCount(), 1)
        self.assertEqual(win.amplicon_table.item(0, 3).text(), "140")

        # 1b. Simple PCR with two Primer Sets -> separate lanes for different primer pairs,
        #     plus a 3-primer multiplex set (>2 primers per set) in its own lane
        win.simple_primer_sets.set_primer_sets([
            ("Pair 1 (5p)", [Primer("F5", f5), Primer("R5", reverse_complement(r5))]),
            ("Pair 2 (3p)", [Primer("F3", f3), Primer("R3", reverse_complement(r3))]),
            (
                "3-Primer Mix",
                [Primer("F5", f5), Primer("R5", reverse_complement(r5)), Primer("R3", reverse_complement(r3))],
            ),
        ])
        simple_multi_lanes = win.run_simulation()
        self.assertEqual(
            [l.name for l in simple_multi_lanes[1:]],
            ["Pair 1 (5p)", "Pair 2 (3p)", "3-Primer Mix"],
        )
        self.assertEqual(len(simple_multi_lanes[1].bands), 1)
        self.assertEqual(len(simple_multi_lanes[2].bands), 1)
        # 3-Primer Mix (F5+R5 nested inside F5+R3): shortest dominant band (140 bp) on gel,
        # larger nested product flagged & preserved in the amplicon table!
        self.assertEqual(len(simple_multi_lanes[3].bands), 1)
        self.assertEqual(int(simple_multi_lanes[3].bands[0].size), 140)
        self.assertEqual(len(simple_multi_lanes[3].meta.get("suppressed_amplicons", [])), 1)
        self.assertEqual(win.amplicon_table.rowCount(), 4)
        nested_rows = [
            win.amplicon_table.item(r, 6).text()
            for r in range(win.amplicon_table.rowCount())
            if "nested" in (win.amplicon_table.item(r, 6).text() or "").lower()
        ]
        self.assertEqual(len(nested_rows), 1)

        # Restore single set for Open Amplicon check
        win.simple_primer_sets.set_primer_sets([
            ("Set 1", [Primer("F5", f5), Primer("R5", reverse_complement(r5))]),
        ])
        # Verify one-click RevComp button flips and restores selected primer row
        win.simple_primers.table.selectRow(1)
        win.simple_primers._revcomp_selected_rows()
        self.assertEqual(win.simple_primers.primers()[1].sequence, r5)
        win.simple_primers._revcomp_selected_rows()
        self.assertEqual(win.simple_primers.primers()[1].sequence, reverse_complement(r5))
        win.run_simulation()

        win.open_selected_amplicons()
        self.assertEqual(len(opened_batches), 1)
        self.assertEqual(len(opened_batches[0][0]), 1)
        self.assertEqual(len(opened_batches[0][0][0].ungapped_sequence_str), 140)
        self.assertGreaterEqual(len(opened_batches[0][0][0].annotations), 1)

        # 2. Genotyping mode (Sample x Primer Set + NTC + co-migration)
        win.set_workflow_mode("genotyping")
        win._geno_generate_standard_samples()
        self.assertEqual([s.name for s in win._geno_samples], ["WT/WT", "Flox/Flox", "WT/Flox", "NTC (H2O)"])
        win._geno_primer_sets = [
            ("5p_loxP", [Primer("F5", f5), Primer("R5", reverse_complement(r5))]),
            ("3p_loxP", [Primer("F3", f3), Primer("R3", reverse_complement(r3))]),
        ]
        win._refresh_geno_pset_list()
        geno_lanes = win.run_simulation()
        # 1 ladder + 4 samples x 2 assays = 9 lanes
        self.assertEqual(len(geno_lanes), 9)
        het_3 = next(l for l in geno_lanes if l.name == "WT/Flox" and l.group_label == "3p_loxP")
        self.assertEqual(len(het_3.bands), 1)
        self.assertTrue(het_3.bands[0].meta["comigrating"])

        # 3. Nested mode
        win.set_workflow_mode("nested")
        win.nested_outer_primers.set_primers([Primer("F5", f5), Primer("R3", reverse_complement(r3))])
        win.nested_inner_primers.set_primers([Primer("F5", f5), Primer("R5", reverse_complement(r5))])
        nested_lanes = win.run_simulation()
        self.assertEqual(len(nested_lanes), 3)  # Ladder + R1 + R2
        self.assertEqual(nested_lanes[2].bands[0].size, 140)

        # 4. Overlap (SOE) mode
        ov = "GGAATTCCAGTCGATCCGTA"
        frag1 = SequenceRecord.from_str("Frag1", f5 + ("A" * 30) + ov)
        frag2 = SequenceRecord.from_str("Frag2", ov + ("T" * 30) + r5)
        win_ov = QtVirtualPcrWindow(records=[frag1, frag2], on_open_records=_capture_open)
        win_ov.set_workflow_mode("overlap")
        win_ov.overlap_primers.set_primers([Primer("F", f5), Primer("R", reverse_complement(r5))])
        ov_lanes = win_ov.run_simulation()
        self.assertEqual(len(ov_lanes), 2)
        self.assertEqual(len(ov_lanes[1].bands), 1)
        self.assertTrue(win_ov.open_fused_btn.isEnabled())

        # 5. Spliced / Exon & cDNA mode (Case A + separate isoform lanes + Open Spliced Isoforms)
        ex1 = f5 + ("A" * 20)
        ex2 = "C" * 50
        ex3 = ("A" * 20) + r5
        g_rec = SequenceRecord.from_str(
            "GeneX",
            ex1 + ("G" * 120) + ex2 + ("T" * 120) + ex3,
            annotations=[
                SequenceAnnotation(label="Iso_Long", category="mRNA", strand="+", segments=[(1, 40), (161, 210), (331, 370)]),
                SequenceAnnotation(label="Iso_Short", category="mRNA", strand="+", segments=[(1, 40), (331, 370)]),
            ],
        )
        win_sp = QtVirtualPcrWindow(records=[g_rec], on_open_records=_capture_open)
        win_sp.set_workflow_mode("spliced")
        win_sp.spliced_primers.set_primers([Primer("F", f5), Primer("R", reverse_complement(r5))])
        sp_lanes = win_sp.run_simulation()
        self.assertEqual([l.name for l in sp_lanes[1:]], ["gDNA", "mRNA / cDNA"])
        self.assertEqual(len(sp_lanes[1].bands), 1)
        self.assertEqual(len(sp_lanes[2].bands), 2)
        self.assertTrue(win_sp.open_spliced_isoforms_btn.isEnabled())

        # Per-isoform lane mode shows gDNA + each spliced CDS/mRNA isoform separately
        win_sp.spliced_sep_isoforms_chk.setChecked(True)
        sp_sep_lanes = win_sp.run_simulation()
        self.assertEqual([l.name for l in sp_sep_lanes[1:]], ["gDNA", "Iso_Long", "Iso_Short"])
        self.assertEqual(int(sp_sep_lanes[1].bands[0].size), 370)
        self.assertEqual(int(sp_sep_lanes[2].bands[0].size), 130)
        self.assertEqual(int(sp_sep_lanes[3].bands[0].size), 80)

        # 6. QtMainWindow entry point wiring
        mw = QtMainWindow(records=[rec_wt, rec_flox])
        before = len(mw._child_windows)
        mw.open_virtual_pcr()
        self.assertEqual(len(mw._child_windows), before + 1)
        self.assertIsInstance(mw._child_windows[-1], QtVirtualPcrWindow)

        for w in (win, win_ov, win_sp, mw):
            w.close()


if __name__ == "__main__":
    unittest.main()
