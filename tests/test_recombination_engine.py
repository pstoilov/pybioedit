"""Comprehensive pure-Python unit tests for Plan 003 (models/recombination.py)."""

from __future__ import annotations

import ast
from pathlib import Path
import unittest

from pybioedit.models.pcr import Primer, PrimerSet, reverse_complement, simulate_genotyping_pcr, simulate_spliced_pcr
from pybioedit.models.recombination import (
    LOX72_REVERSAL_NOTE,
    MOTIFS_BY_NAME,
    are_sites_compatible,
    audit_recombination_annotations,
    build_corrected_site_annotations,
    find_recombination_sites,
    recombine_site_pair,
    simulate_recombination,
    simulate_recombination_combinations,
    simulate_recombination_sequence,
)
from pybioedit.models.sequence import SequenceAnnotation, SequenceRecord
from pybioedit.models.splicing import extract_spliced_isoforms

LOXP = MOTIFS_BY_NAME["loxP"].sequence
LOX2272 = MOTIFS_BY_NAME["lox2272"].sequence
LOX511 = MOTIFS_BY_NAME["lox511"].sequence
LOX71 = MOTIFS_BY_NAME["lox71"].sequence
LOX66 = MOTIFS_BY_NAME["lox66"].sequence
LOX72 = MOTIFS_BY_NAME["lox72"].sequence
FRT34 = MOTIFS_BY_NAME["FRT"].sequence
FRT48 = MOTIFS_BY_NAME["FRT-48"].sequence
F3 = MOTIFS_BY_NAME["F3"].sequence
ROXP = MOTIFS_BY_NAME["roxP"].sequence
ROX12 = MOTIFS_BY_NAME["rox12"].sequence
VLOXP = MOTIFS_BY_NAME["VloxP"].sequence
VLOX2272 = MOTIFS_BY_NAME["Vlox2272"].sequence


class TestRecombinationEngine(unittest.TestCase):
    def test_recombination_module_has_zero_qt_imports(self) -> None:
        mod_path = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "models" / "recombination.py"
        tree = ast.parse(mod_path.read_text(encoding="utf-8"), filename=str(mod_path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    self.assertFalse(alias.name.startswith(("PySide6", "PyQt6", "PyQt5")))
            elif isinstance(node, ast.ImportFrom) and node.module:
                self.assertFalse(node.module.startswith(("PySide6", "PyQt6", "PyQt5")))

    def test_detects_all_four_recombinases_frt48_precedence_and_circular_wrap(self) -> None:
        spacer = "ACGT" * 5
        seq = (
            spacer
            + LOXP
            + spacer
            + reverse_complement(LOX2272)
            + spacer
            + FRT48
            + spacer
            + F3
            + spacer
            + ROXP
            + spacer
            + reverse_complement(ROX12)
            + spacer
            + VLOXP
            + spacer
            + VLOX2272
            + spacer
        )
        rec = SequenceRecord.from_str("AllSites", seq)
        sites = find_recombination_sites(rec)

        # FRT-48 must NOT also emit its embedded 34-bp FRT core
        self.assertEqual(
            [(s.motif_name, s.recombinase, s.strand) for s in sites],
            [
                ("loxP", "Cre", "+"),
                ("lox2272", "Cre", "-"),
                ("FRT-48", "Flp", "+"),
                ("F3", "Flp", "+"),
                ("roxP", "Dre", "+"),
                ("rox12", "Dre", "-"),
                ("VloxP", "VCre", "+"),
                ("Vlox2272", "VCre", "+"),
            ],
        )
        # Heterospecific sites are incompatible
        self.assertFalse(are_sites_compatible(sites[0], sites[1]))  # loxP vs lox2272
        self.assertFalse(are_sites_compatible(sites[2], sites[3]))  # FRT-48 vs F3
        self.assertFalse(are_sites_compatible(sites[4], sites[5]))  # roxP vs rox12
        self.assertFalse(are_sites_compatible(sites[6], sites[7]))  # VloxP vs Vlox2272

        # Circular origin wrap-around detection (split loxP across end -> start)
        circ_seq = LOXP[14:] + ("G" * 80) + LOXP[:14]
        circ = SequenceRecord.from_str("CircWrap", circ_seq, topology="circular")
        c_sites = find_recombination_sites(circ)
        self.assertEqual(len(c_sites), 1)
        self.assertTrue(c_sites[0].wraps_origin)
        self.assertEqual(c_sites[0].motif_name, "loxP")

    def test_arm_mismatch_tolerance_keeps_spacer_strict(self) -> None:
        # 1-bp mismatch in left arm of loxP -> found with max_arm_mismatches=1, not 0
        mut_arm = "C" + LOXP[1:]
        rec = SequenceRecord.from_str("ArmMut", "AAAA" + mut_arm + "TTTT")
        self.assertEqual(len(find_recombination_sites(rec, max_arm_mismatches=0)), 0)
        hits = find_recombination_sites(rec, max_arm_mismatches=1)
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0].motif_name, "loxP")
        self.assertEqual(hits[0].mismatches, 1)

        # 1-bp mismatch in 8-bp spacer -> never matches loxP even with max_arm_mismatches=2
        mut_spacer = LOXP[:13] + "CCATACAT" + LOXP[21:]
        rec_sp = SequenceRecord.from_str("SpacerMut", "AAAA" + mut_spacer + "TTTT")
        self.assertEqual(len(find_recombination_sites(rec_sp, max_arm_mismatches=2)), 0)

    def test_annotation_audit_detects_errors_and_auto_fixes(self) -> None:
        # Construct with:
        # 1) loxP (+) at 21..54, annotated with WRONG strand '-'
        # 2) lox2272 (+) at 75..108, annotated with WRONG name 'loxP' and truncated coords 76..107
        # 3) bogus 'FRT' annotation at 120..153 that doesn't match any motif
        # 4) unannotated roxP (+) at 170..201
        seq = ("A" * 20) + LOXP + ("C" * 20) + LOX2272 + ("G" * 61) + ROXP + ("T" * 20)
        rec = SequenceRecord.from_str(
            "AuditSeq",
            seq,
            annotations=[
                SequenceAnnotation(label="loxP", name="loxP", start=21, end=54, category="Recombination Site", strand="-"),
                SequenceAnnotation(label="loxP", name="loxP", start=76, end=107, category="Recombination Site", strand="+"),
                SequenceAnnotation(label="FRT", name="FRT", start=120, end=153, category="Recombination Site", strand="+"),
            ],
        )
        detected, issues = audit_recombination_annotations(rec)
        self.assertEqual([s.motif_name for s in detected], ["loxP", "lox2272", "roxP"])
        kinds = {i.kind for i in issues}
        self.assertIn("strand_mismatch", kinds)
        self.assertIn("coord_mismatch", kinds)
        self.assertIn("variant_mismatch", kinds)
        self.assertIn("mutated_or_unrecognized", kinds)
        self.assertIn("unannotated_site", kinds)

        # Applying corrected annotations resolves all strand/coord/variant/unannotated issues
        fixed_rec = rec.clone()
        fixed_rec.annotations = build_corrected_site_annotations(rec)
        _, post_issues = audit_recombination_annotations(fixed_rec)
        # Only the genuinely mutated/unrecognized bogus FRT remains flagged
        self.assertEqual([i.kind for i in post_issues], ["mutated_or_unrecognized"])

    def test_cko_flp_then_cre_with_multisegment_cds_and_virtual_pcr_genotyping(self) -> None:
        # Build a realistic cKO targeting allele:
        # Exon1 (40 bp) - Intron1a - loxP(+) - Exon2 (50 bp) - FRT(+) - Neo (80 bp) - FRT(+) - loxP(+) - Intron2b - Exon3 (40 bp)
        f_up = "ATGCTAGCTGATCGATGCTA"
        r_dn = "CCTGAAGGTTCCAGTGGATC"
        ex1 = f_up + ("A" * 20)
        in1a = "G" * 30
        ex2 = "C" * 50
        neo = "T" * 80
        in2b = "G" * 30
        ex3 = ("A" * 20) + r_dn

        s_ex1 = 1
        e_ex1 = len(ex1)
        s_lox1 = e_ex1 + len(in1a) + 1
        s_ex2 = s_lox1 + len(LOXP)
        e_ex2 = s_ex2 + len(ex2) - 1
        s_frt1 = e_ex2 + 1
        s_neo = s_frt1 + len(FRT34)
        e_neo = s_neo + len(neo) - 1
        s_frt2 = e_neo + 1
        s_lox2 = s_frt2 + len(FRT34)
        s_ex3 = s_lox2 + len(LOXP) + len(in2b)
        e_ex3 = s_ex3 + len(ex3) - 1

        seq = ex1 + in1a + LOXP + ex2 + FRT34 + neo + FRT34 + LOXP + in2b + ex3
        targeted = SequenceRecord.from_str(
            "Gene_Targeted",
            seq,
            annotations=[
                SequenceAnnotation(
                    label="Gene_mRNA",
                    name="Gene_mRNA",
                    category="mRNA",
                    strand="+",
                    segments=[(s_ex1, e_ex1), (s_ex2, e_ex2), (s_ex3, e_ex3)],
                ),
                SequenceAnnotation(label="Neo", name="Neo", category="Resistance", strand="+", start=s_neo, end=e_neo),
            ],
        )

        # Run sequential Flp -> Cre with intermediate (Floxed) and final (KO) plus episomes
        prods = simulate_recombination_sequence(
            targeted, ["Flp", "Cre"], include_intermediates=True, include_episome=True
        )
        floxed = next(p for p in prods if p.recombinase_path == ("Flp",) and not p.is_episome)
        ko = next(p for p in prods if p.recombinase_path == ("Flp", "Cre") and not p.is_episome)
        episomes = [p for p in prods if p.is_episome]

        # Floxed excised Neo + 1 FRT (80 + 34 = 114 bp); Neo annotation moved to episome
        self.assertEqual(floxed.delta_bp, -(len(neo) + len(FRT34)))
        self.assertFalse(any(a.name == "Neo" for a in floxed.record.annotations))
        self.assertTrue(any(any(a.name == "Neo" for a in ep.record.annotations) for ep in episomes))
        self.assertTrue(all(ep.record.topology == "circular" for ep in episomes))

        # KO excised Exon2 + 1 FRT scar + 1 loxP
        self.assertEqual(len(ko.record.ungapped_sequence_str), len(ex1) + len(in1a) + len(LOXP) + len(in2b) + len(ex3))
        # Multi-segment mRNA annotation on KO must now have ONLY Exon1 and Exon3 (Exon2 removed!)
        ko_mrna = next(a for a in ko.record.annotations if a.name == "Gene_mRNA")
        self.assertEqual(len(ko_mrna.segments), 2)
        ko_isoforms = extract_spliced_isoforms(ko.record)
        self.assertEqual(len(ko_isoforms), 1)
        self.assertEqual(ko_isoforms[0].ungapped_sequence_str, ex1 + ex3)

        # Verify seamless handoff into Virtual PCR (RT-PCR + Genotyping)
        pset = PrimerSet("Ex1_3", (Primer("F", f_up), Primer("R", reverse_complement(r_dn))))
        rt_flox = simulate_spliced_pcr(pset, genomic_record=floxed.record)
        rt_ko = simulate_spliced_pcr(pset, genomic_record=ko.record)
        self.assertEqual([a.length for a in rt_flox["mRNA / cDNA"]], [130])  # Ex1 + Ex2 + Ex3
        self.assertEqual([a.length for a in rt_ko["mRNA / cDNA"]], [80])     # Ex1 + Ex3 (Ex2 excised!)

    def test_lox71_lox66_produces_lox72_scar_and_reversal_caveat(self) -> None:
        # Direct repeats: lox71(+) ... cargo ... lox66(+) -> main has lox72(+), episome has loxP(+)
        cargo = "A" * 40 + "G" * 20
        seq_dir = ("C" * 25) + LOX71 + cargo + LOX66 + ("T" * 25)
        rec_dir = SequenceRecord.from_str("Direct71_66", seq_dir)
        sites = find_recombination_sites(rec_dir)
        self.assertEqual([s.motif_name for s in sites], ["lox71", "lox66"])

        main_p, epi_p = recombine_site_pair(rec_dir, sites[0], sites[1], include_episome=True)
        self.assertIn(LOX72, main_p.record.ungapped_sequence_str)
        self.assertIn(LOX72_REVERSAL_NOTE, main_p.warnings)
        self.assertIsNotNone(epi_p)
        assert epi_p is not None
        self.assertTrue(epi_p.record.ungapped_sequence_str.startswith(LOXP))

        # Inverted repeats: lox71(+) ... cargo ... lox66(-) -> produces lox72(+) and loxP(-) and stops!
        cargo_inv = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"
        seq_inv = ("C" * 20) + LOX71 + cargo_inv + reverse_complement(LOX66) + ("T" * 20)
        rec_inv = SequenceRecord.from_str(
            "Inv71_66",
            seq_inv,
            annotations=[
                SequenceAnnotation(
                    label="GFP",
                    name="GFP",
                    category="CDS",
                    strand="+",
                    start=20 + len(LOX71) + 1,
                    end=20 + len(LOX71) + len(cargo_inv),
                )
            ],
        )
        inv_prods = simulate_recombination(rec_inv, "Cre")
        self.assertEqual(len(inv_prods), 1)
        inv_rec = inv_prods[0].record
        self.assertIn(LOX72, inv_rec.ungapped_sequence_str)
        self.assertIn(reverse_complement(LOXP), inv_rec.ungapped_sequence_str)
        self.assertIn(reverse_complement(cargo_inv), inv_rec.ungapped_sequence_str)
        self.assertIn(LOX72_REVERSAL_NOTE, inv_prods[0].warnings)
        # GFP annotation inside inverted cargo must flip strand '+' -> '-'
        gfp = next(a for a in inv_rec.annotations if a.name == "GFP")
        self.assertEqual(gfp.strand, "-")

        # Running Cre again on the lox72 + loxP product yields NO further recombination (lox72 is low-activity)
        self.assertEqual(simulate_recombination(inv_rec, "Cre"), [])

    def test_flex_dio_cascade_locks_inverted_cargo(self) -> None:
        # Classic FLEx / DIO switch: loxP(+) - lox2272(+) - [Cargo (reverse)] - loxP(-) - lox2272(-)
        cargo = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"
        seq = (
            ("A" * 20)
            + LOXP
            + ("C" * 10)
            + LOX2272
            + ("G" * 10)
            + reverse_complement(cargo)
            + ("T" * 10)
            + reverse_complement(LOXP)
            + ("C" * 10)
            + reverse_complement(LOX2272)
            + ("A" * 20)
        )
        rec = SequenceRecord.from_str("DIO_Switch", seq)
        term_prods = simulate_recombination(rec, "Cre", include_intermediates=False)
        # Both equivalent FLEx lock pathways invert the cargo and excise one site of one pair
        self.assertGreaterEqual(len(term_prods), 1)
        for p in term_prods:
            self.assertEqual(p.event_type, "FLEx / DIO")
            self.assertIn(cargo, p.record.ungapped_sequence_str)
            # Only 1 loxP and 1 lox2272 remain -> no further Cre recombination possible
            self.assertEqual(simulate_recombination(p.record, "Cre"), [])

    def test_three_loxp_terminal_and_partial_intermediates(self) -> None:
        seq = ("A" * 20) + LOXP + ("C" * 40) + LOXP + ("G" * 60) + LOXP + ("T" * 20)
        rec = SequenceRecord.from_str("ThreeLox", seq)

        term_only = simulate_recombination(rec, "Cre", include_intermediates=False)
        self.assertEqual(len(term_only), 1)
        self.assertEqual(len(term_only[0].record.ungapped_sequence_str), 20 + len(LOXP) + 20)

        with_partial = simulate_recombination(rec, "Cre", include_intermediates=True)
        lengths = sorted(len(p.record.ungapped_sequence_str) for p in with_partial)
        # Terminal (74 bp) + partial Δ1 (134 + 34? 20+34+60+34+20=168) + partial Δ2 (20+34+40+34+20=148)
        self.assertEqual(lengths, [74, 148, 168])

    def test_mixed_site_combinations_detect_interleaved_order_dependence(self) -> None:
        # Interleaved sites: loxP(+) - FRT(+) - loxP(+) - Cargo - FRT(+)
        # Cre->Flp removes FRT1 so Cargo remains; Flp->Cre removes loxP2+Cargo so Cargo is excised!
        cargo = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"
        seq = ("A" * 15) + LOXP + ("C" * 15) + FRT34 + ("G" * 15) + LOXP + cargo + FRT34 + ("T" * 15)
        rec = SequenceRecord.from_str("Interleaved", seq)

        combos = simulate_recombination_combinations(rec)
        paths = [p.recombinase_path for p in combos]
        self.assertIn(("Cre",), paths)
        self.assertIn(("Flp",), paths)
        self.assertIn(("Cre", "Flp"), paths)
        self.assertIn(("Flp", "Cre"), paths)

        cre_flp = next(p for p in combos if p.recombinase_path == ("Cre", "Flp"))
        flp_cre = next(p for p in combos if p.recombinase_path == ("Flp", "Cre"))
        self.assertIn(cargo, cre_flp.record.ungapped_sequence_str)
        self.assertNotIn(cargo, flp_cre.record.ungapped_sequence_str)
        self.assertTrue(any("Order-dependent" in w for w in cre_flp.warnings))
        self.assertTrue(any("Order-dependent" in w for w in flp_cre.warnings))

    def test_dre_and_vcre_excision_and_inversion(self) -> None:
        # Dre excision via roxP + VCre inversion via VloxP
        cargo = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"
        dre_rec = SequenceRecord.from_str("DreTest", ("A" * 15) + ROXP + cargo + ROXP + ("T" * 15))
        dre_out = simulate_recombination(dre_rec, "Dre")
        self.assertEqual(len(dre_out), 1)
        self.assertEqual(dre_out[0].event_type, "Excision")
        self.assertNotIn(cargo, dre_out[0].record.ungapped_sequence_str)

        vcre_rec = SequenceRecord.from_str(
            "VCreTest", ("A" * 15) + VLOXP + cargo + reverse_complement(VLOXP) + ("T" * 15)
        )
        vcre_out = simulate_recombination(vcre_rec, "VCre")
        self.assertEqual(len(vcre_out), 1)
        self.assertEqual(vcre_out[0].event_type, "Inversion")
        self.assertIn(reverse_complement(cargo), vcre_out[0].record.ungapped_sequence_str)

    def test_audit_ignores_primer_names_and_matches_plannotate_frt5_and_lox2272(self) -> None:
        # Verify canonical lox2272 '+' strand matches Lee & Saito / SnapGene / pLannotate (GGATACTT)
        self.assertEqual(MOTIFS_BY_NAME["lox2272"].spacer, "GGATACTT")
        f5 = MOTIFS_BY_NAME["F5"].sequence
        seq = ("A" * 20) + f5 + ("C" * 20) + LOX2272 + ("G" * 20)
        rec = SequenceRecord.from_str(
            "PlanAnnot",
            seq,
            annotations=[
                SequenceAnnotation(
                    label="LoxP-F primer",
                    name="Psmb2-LoxP-F genotyping primer",
                    start=1,
                    end=20,
                    strand="+",
                    category="Primer site",
                ),
                SequenceAnnotation(
                    label="Frt5",
                    name="Frt5 recombination site",
                    start=21,
                    end=20 + len(f5),
                    strand="+",
                    category="protein-bind",
                ),
                SequenceAnnotation(
                    label="lox2272",
                    name="lox2272",
                    start=20 + len(f5) + 21,
                    end=20 + len(f5) + 20 + len(LOX2272),
                    strand="+",
                    category="protein_bind",
                ),
            ],
        )
        sites, issues = audit_recombination_annotations(rec)
        self.assertEqual(len(sites), 2)
        self.assertEqual(issues, [])


if __name__ == "__main__":
    unittest.main()
