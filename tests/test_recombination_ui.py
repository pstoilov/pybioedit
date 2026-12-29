"""UI, keybinding, and integration tests for Plan 003 — Site-Specific Recombination."""

from __future__ import annotations

import unittest
from pathlib import Path

from pybioedit.config.keybindings import (
    ACTION_GROUPS,
    ACTION_LABELS,
    DEFAULT_KEYBINDINGS,
    detect_shortcut_conflicts,
)
from pybioedit.models import (
    LOX72_REVERSAL_NOTE,
    MOTIFS_BY_NAME,
    SequenceAnnotation,
    SequenceRecord,
)

ROOT = Path(__file__).resolve().parents[1]


def _build_cko_record_with_bad_annotation() -> SequenceRecord:
    """Build a classic cKO construct (FRT-Neo-FRT + loxP-Exon2-loxP) with one flipped loxP annotation."""
    frt = MOTIFS_BY_NAME["FRT"].sequence
    loxp = MOTIFS_BY_NAME["loxP"].sequence
    parts = [
        "GCTAGCTAGCTA" * 5,          # 60 bp 5' arm
        frt,                         # 61..94
        "ATGGCCCTGAAAGGGCCC" * 5,    # 90 bp Neo cassette
        frt,                         # 185..218
        "TTAACCGGAATTCCGG" * 3,      # 48 bp spacer
        loxp,                        # 267..300
        "ATGCGATCGATCGATCGATC" * 5,  # 100 bp Exon2
        loxp,                        # 401..434
        "CCGGAATTGGCC" * 5,          # 60 bp 3' arm
    ]
    seq = "".join(parts)
    neo_start = 60 + len(frt) + 1
    neo_end = neo_start + 90 - 1
    lox1_start = 60 + len(frt) + 90 + len(frt) + 48 + 1
    lox1_end = lox1_start + len(loxp) - 1
    ex2_start = lox1_end + 1
    ex2_end = ex2_start + 100 - 1
    return SequenceRecord(
        name="GeneX_cKO",
        seq=list(seq),
        topology="linear",
        annotations=[
            SequenceAnnotation(label="Neo", name="Neo", start=neo_start, end=neo_end, strand="+", category="CDS"),
            SequenceAnnotation(label="Exon2", name="Exon2", start=ex2_start, end=ex2_end, strand="+", category="Exon"),
            # Deliberately wrong strand on loxP_1 to test Site Audit + Fix
            SequenceAnnotation(
                label="loxP_bad",
                name="loxP_bad",
                start=lox1_start,
                end=lox1_end,
                strand="-",
                category="Recombination Site",
            ),
        ],
    )


class TestRecombinationWiring(unittest.TestCase):
    def test_recombination_keybinding_registered_without_conflicts(self):
        self.assertIn("tool.recombination", ACTION_LABELS)
        grouped = {aid for _, ids in ACTION_GROUPS for aid in ids}
        self.assertIn("tool.recombination", grouped)
        self.assertEqual(detect_shortcut_conflicts(DEFAULT_KEYBINDINGS), {})

    def test_source_wiring_in_main_editor_and_plasmid_windows(self):
        main_src = (ROOT / "src/pybioedit/ui_qt/main_window.py").read_text(encoding="utf-8")
        editor_src = (ROOT / "src/pybioedit/ui_qt/seq_editor_window.py").read_text(encoding="utf-8")
        plasmid_src = (ROOT / "src/pybioedit/ui_qt/plasmid_map_window.py").read_text(encoding="utf-8")

        self.assertIn('"tool.recombination"', main_src)
        self.assertIn("def open_recombination_window", main_src)
        self.assertIn("QtRecombinationWindow", main_src)

        self.assertIn("def _open_recombination", editor_src)
        self.assertIn("QtRecombinationWindow", editor_src)

        self.assertIn("def open_recombination_window", plasmid_src)
        self.assertIn("QtRecombinationWindow", plasmid_src)


class TestRecombinationQtWindow(unittest.TestCase):
    def test_live_qt_recombination_window_all_modes_audit_and_pcr_handoff(self):
        try:
            from PySide6.QtWidgets import QApplication
            from pybioedit.ui_qt.main_window import QtMainWindow
            from pybioedit.ui_qt.pcr_window import QtVirtualPcrWindow
            from pybioedit.ui_qt.recombination_dialog import QtRecombinationWindow
        except Exception as exc:
            self.skipTest(f"PySide6 unavailable: {exc}")

        app = QApplication.instance() or QApplication([])
        self.assertIsNotNone(app)

        cko = _build_cko_record_with_bad_annotation()
        lox71 = MOTIFS_BY_NAME["lox71"].sequence
        lox66 = MOTIFS_BY_NAME["lox66"].sequence
        lox72_rec = SequenceRecord(
            name="Lox71_66_Construct",
            seq=list("ACGT" * 15 + lox71 + "GGCCAATT" * 10 + lox66 + "TGCA" * 15),
            topology="linear",
        )

        opened_batches: list[tuple[list[SequenceRecord], str | None]] = []
        appended_batches: list[list[SequenceRecord]] = []
        applied_anns: list[tuple[int, list[SequenceAnnotation]]] = []
        sent_pcr: list[list[SequenceRecord]] = []

        win = QtRecombinationWindow(
            records=[cko, lox72_rec],
            initial_record_idx=0,
            on_open_records=lambda recs, title: opened_batches.append((recs, title)),
            on_append_records=lambda recs: appended_batches.append(recs),
            on_apply_site_annotations=lambda idx, anns: applied_anns.append((idx, anns)),
            on_send_to_pcr=lambda alleles: sent_pcr.append(alleles),
        )
        try:
            # 1. Site detection & Audit alert
            self.assertEqual(len(win.detected_sites), 4)
            self.assertGreater(len(win.audit_issues), 0)
            self.assertTrue(any(i.kind == "strand_mismatch" for i in win.audit_issues))

            # Apply one-click Fix / Annotate Sites
            win.apply_corrected_site_annotations()
            self.assertEqual(len(applied_anns), 1)
            self.assertEqual(applied_anns[0][0], 0)
            self.assertEqual(len(win.audit_issues), 0)

            # 2. Single recombinase mode (Cre vs Flp)
            win.set_mode("single")
            cre_idx = win.single_recomb_cb.findData("Cre")
            win.single_recomb_cb.setCurrentIndex(cre_idx)
            prods_cre = win.run_simulation()
            self.assertEqual(len(prods_cre), 1)
            self.assertEqual(prods_cre[0].event_type, "Excision")
            self.assertNotIn("Exon2", [a.name for a in prods_cre[0].record.annotations])

            # 3. Ordered sequence mode (Flp -> Cre with intermediates)
            win.set_mode("sequence")
            win.set_recombinase_sequence(["Flp", "Cre"])
            win.seq_intermediates_chk.setChecked(True)
            prods_seq = win.run_simulation()
            self.assertGreaterEqual(len(prods_seq), 2)
            # Floxed allele keeps Exon2, loses Neo; KO allele loses both
            self.assertTrue(
                any(
                    "Exon2" in [a.name for a in p.record.annotations]
                    and "Neo" not in [a.name for a in p.record.annotations]
                    for p in prods_seq
                )
            )

            # 4. Compare combinations mode
            win.set_mode("combinations")
            prods_combo = win.run_simulation()
            self.assertGreaterEqual(len(prods_combo), 3)

            # 5. Explicit pairwise mode with episome
            win.set_mode("pairwise")
            win.include_episome_chk.setChecked(True)
            prods_pair = win.run_simulation()
            self.assertEqual(len(prods_pair), 2)
            self.assertTrue(any(p.is_episome for p in prods_pair))

            # 6. Open / Append / Send to Virtual PCR callbacks
            win.products_table.selectRow(0)
            win.open_selected_products()
            self.assertEqual(len(opened_batches), 1)
            self.assertEqual(len(opened_batches[0][0]), 1)

            win.append_selected_products()
            self.assertEqual(len(appended_batches), 1)

            win.send_selected_to_virtual_pcr()
            self.assertEqual(len(sent_pcr), 1)
            # Input allele + selected recombined product
            self.assertEqual(len(sent_pcr[0]), 2)
            self.assertEqual(sent_pcr[0][0].name, "GeneX_cKO")

            # 7. Switch to lox71 x lox66 record and confirm lox72 caveat is shown in details
            win.include_episome_chk.setChecked(False)
            win.set_mode("single")
            win.record_cb.setCurrentIndex(1)
            self.assertEqual(len(win.products), 1)
            self.assertIn("high levels of Cre", win.detail_text.toPlainText())
            self.assertIn(LOX72_REVERSAL_NOTE, win.detail_text.toPlainText())
        finally:
            win.close()

        # 8. Main window integration & live Virtual PCR Genotyping handoff
        mw = QtMainWindow()
        try:
            mw.controller.records = [cko.clone()]
            mw._refresh_canvas()
            mw.open_recombination_window()
            recomb_wins = [w for w in mw._child_windows if isinstance(w, QtRecombinationWindow)]
            self.assertEqual(len(recomb_wins), 1)
            rwin = recomb_wins[0]
            rwin.products_table.selectRow(0)
            rwin.send_selected_to_virtual_pcr()
            pcr_wins = [w for w in mw._child_windows if isinstance(w, QtVirtualPcrWindow)]
            self.assertEqual(len(pcr_wins), 1)
            self.assertEqual(pcr_wins[0].current_workflow_mode(), "genotyping")
            self.assertEqual(len(pcr_wins[0].template_pool), 2)
            pcr_wins[0].close()
            rwin.close()
        finally:
            mw.close()


if __name__ == "__main__":
    unittest.main()
