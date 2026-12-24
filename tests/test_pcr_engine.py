"""Unit tests for the pure-Python Virtual PCR engine (models/pcr.py)."""

from __future__ import annotations

import ast
import unittest
from pathlib import Path

from pybioedit.models.pcr import (
    Primer,
    PrimerSet,
    amplicons_to_gel_lanes,
    build_standard_genotyping_samples,
    deduplicate_amplicons,
    extract_primers_from_annotations,
    extract_spliced_isoforms,
    primer_from_record,
    reverse_complement,
    simulate_genotyping_pcr,
    simulate_nested_pcr,
    simulate_overlap_pcr,
    simulate_pcr_reaction,
    simulate_spliced_pcr,
    stitch_overlapping_templates,
)
from pybioedit.models.sequence import SequenceAnnotation, SequenceRecord


class TestPcrEngine(unittest.TestCase):
    def test_pcr_module_has_zero_qt_imports(self) -> None:
        pcr_path = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "models" / "pcr.py"
        tree = ast.parse(pcr_path.read_text(encoding="utf-8"), filename=str(pcr_path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    self.assertFalse(alias.name.startswith(("PySide6", "PyQt6", "PyQt5")))
            elif isinstance(node, ast.ImportFrom) and node.module:
                self.assertFalse(node.module.startswith(("PySide6", "PyQt6", "PyQt5")))

    def test_simple_pcr_with_5prime_tail_iupac_and_annotation_shift(self) -> None:
        left = "GCTAGCTAGCTA"
        f_bind = "ATGCTAGCTGATCGATGCTA"
        mid = "C" * 80
        r_plus = "CCTGAAGGTTCCAGTGGATC"
        right = "GCTAGCTAGCTA"
        seq = left + f_bind + mid + r_plus + right

        feat_start = len(left) + len(f_bind) + 1
        feat_end = feat_start + 25
        tpl = SequenceRecord.from_str(
            "T1",
            seq,
            annotations=[
                SequenceAnnotation(label="FeatA", start=feat_start, end=feat_end, category="CDS", strand="+")
            ],
        )

        # Forward primer: 6 bp 5' tail + IUPAC 'R' at 3rd binding base matching 'G'
        f1 = Primer("F1", "GAATTCATRCTAGCTGATCGATGCTA")
        r1 = Primer("R1", "AAGCTT" + reverse_complement(r_plus))
        amps = simulate_pcr_reaction([tpl], PrimerSet("S1", (f1, r1)))

        self.assertEqual(len(amps), 1)
        amp = amps[0]
        core = f_bind + mid + r_plus
        self.assertEqual(amp.sequence, "GAATTC" + core + reverse_complement("AAGCTT"))
        self.assertEqual(amp.length, len(core) + 12)
        self.assertEqual(len(amp.annotations), 1)
        self.assertEqual(amp.annotations[0].start, len(f_bind) + 1 + 6)

        rec = amp.to_sequence_record()
        self.assertEqual(rec.ungapped_sequence_str, amp.sequence)
        self.assertEqual(rec.topology, "linear")
        self.assertEqual(rec.molecule_type, "DNA")
        self.assertEqual(len(rec.annotations), 1)

    def test_circular_origin_wraparound(self) -> None:
        seg_start = "ATGCTAGCTGATCGATGCTA"
        mid = "G" * 80
        seg_end = "CCTGAAGGTTCCAGTGGATC"
        circ = SequenceRecord.from_str(
            "C1",
            seg_start + mid + seg_end,
            topology="circular",
            annotations=[
                SequenceAnnotation(label="OriginMark", start=1, end=10, category="Other", strand="+")
            ],
        )

        amps = simulate_pcr_reaction(
            [circ],
            PrimerSet("Wrap", (Primer("FW", seg_end), Primer("RW", reverse_complement(seg_start)))),
        )
        self.assertEqual(len(amps), 1)
        self.assertEqual(amps[0].sequence, seg_end + seg_start)
        self.assertEqual(amps[0].length, 40)
        self.assertEqual(len(amps[0].annotations), 1)
        self.assertEqual(amps[0].annotations[0].start, 21)
        self.assertEqual(amps[0].annotations[0].end, 30)

    def test_nested_pcr_two_stages(self) -> None:
        out_f = "ATGCTAGCTGATCGATGCTA"
        in_f = "GGAATTCCAGTCGATCCGTA"
        core = "C" * 50
        in_r = "CCTGAAGGTTCCAGTGGATC"
        out_r = "TTGCAAGGCTTAGCCTGGAC"
        seq = "AAAA" + out_f + "CCCC" + in_f + core + in_r + "TTTT" + out_r + "GGGG"
        tpl = SequenceRecord.from_str("N1", seq)

        outer = PrimerSet("Outer", (Primer("OF", out_f), Primer("OR", reverse_complement(out_r))))
        inner = PrimerSet("Inner", (Primer("IF", in_f), Primer("IR", reverse_complement(in_r))))

        r1, r2 = simulate_nested_pcr(tpl, outer, inner)
        self.assertEqual(len(r1), 1)
        self.assertEqual(len(r2), 1)
        self.assertGreater(r1[0].length, r2[0].length)
        self.assertEqual(r2[0].sequence, in_f + core + in_r)

    def test_genotyping_sample_by_primer_set_ntc_dedup_and_comigration(self) -> None:
        f5 = "ATGCTAGCTGATCGATGCTA"
        r5 = "CCTGAAGGTTCCAGTGGATC"
        f3 = "GGAATTCCAGTCGATCCGTA"
        r3 = "TTGCAAGGCTTAGCCTGGAC"

        a1_seq = f5 + ("A" * 100) + r5 + ("C" * 40) + f3 + ("G" * 100) + r3
        a2_seq = f5 + ("A" * 134) + r5 + ("C" * 40) + f3 + ("G" * 104) + r3

        templates = {
            "A1": SequenceRecord.from_str("A1", a1_seq),
            "A2": SequenceRecord.from_str("A2", a2_seq),
        }
        samples = build_standard_genotyping_samples(["A1", "A2"], include_ntc=True)
        self.assertEqual([s.name for s in samples], ["A1/A1", "A2/A2", "A1/A2", "NTC (H2O)"])

        pset1 = PrimerSet("Assay1", (Primer("F5", f5), Primer("R5", reverse_complement(r5))))
        pset2 = PrimerSet("Assay2", (Primer("F3", f3), Primer("R3", reverse_complement(r3))))

        geno = simulate_genotyping_pcr(templates, samples, [pset1, pset2])
        self.assertEqual(len(geno), 8)

        lanes = amplicons_to_gel_lanes(geno, comigration_rel_tol=0.05)
        self.assertEqual(len(lanes), 9)
        self.assertTrue(lanes[0].is_ladder)

        # Assay1 het: 140 bp vs 174 bp -> 2 resolved bands
        het1 = next(l for l in lanes if l.name == "A1/A2" and l.group_label == "Assay1")
        self.assertEqual(len(het1.bands), 2)
        self.assertFalse(het1.bands[0].meta["comigrating"])

        # Assay2 het: 140 bp vs 144 bp -> co-migrating within 5% tolerance
        het2 = next(l for l in lanes if l.name == "A1/A2" and l.group_label == "Assay2")
        self.assertEqual(len(het2.bands), 1)
        self.assertTrue(het2.bands[0].meta["comigrating"])
        self.assertIn("(2x)", het2.bands[0].label)
        self.assertIn("Co-migrating bands", het2.bands[0].tooltip)

        # Deduplication removes identical-sequence copies within one lane
        hom1_amps = next(a for s, p, a in geno if s == "A1/A1" and p == "Assay1")
        self.assertEqual(len(deduplicate_amplicons(hom1_amps + hom1_amps)), 1)

        # NTC lanes have 0 bands
        ntc_lanes = [l for l in lanes if l.name == "NTC (H2O)"]
        self.assertEqual(len(ntc_lanes), 2)
        self.assertTrue(all(len(l.bands) == 0 for l in ntc_lanes))
        self.assertTrue(all(l.note == "No product" for l in ntc_lanes))

    def test_overlap_pcr_two_fragments_forward_and_revcomp(self) -> None:
        f_seq = "ATGCTAGCTGATCGATGCTA"
        ov = "GGAATTCCAGTCGATCCGTA"
        r_plus = "CCTGAAGGTTCCAGTGGATC"
        frag1 = SequenceRecord.from_str("Frag1", f_seq + ("A" * 30) + ov)
        frag2_seq = ov + ("T" * 30) + r_plus
        frag2 = SequenceRecord.from_str("Frag2", frag2_seq)

        flanking = PrimerSet("OV", (Primer("F", f_seq), Primer("R", reverse_complement(r_plus))))
        fused, amps = simulate_overlap_pcr([frag1, frag2], flanking, min_overlap=15)

        expected = f_seq + ("A" * 30) + ov + ("T" * 30) + r_plus
        self.assertEqual(len(fused), 1)
        self.assertEqual(len(amps), 1)
        self.assertEqual(amps[0].sequence, expected)

        # Also verify stitching when the second fragment is given on the reverse strand
        frag2_rc = SequenceRecord.from_str("Frag2_rc", reverse_complement(frag2_seq))
        fused_rc = stitch_overlapping_templates([frag1, frag2_rc], min_overlap=15)
        self.assertEqual(len(fused_rc), 1)
        self.assertEqual(fused_rc[0].ungapped_sequence_str, expected)

    def test_spliced_exon_pcr_case_a_and_cdna_collection(self) -> None:
        ex1 = "ATGCTAGCTGATCGATGCTA" + ("A" * 20)
        in1 = "G" * 120
        ex2 = "C" * 50
        in2 = "T" * 120
        ex3 = ("A" * 20) + "CCTGAAGGTTCCAGTGGATC"
        g_rec = SequenceRecord.from_str(
            "G1",
            ex1 + in1 + ex2 + in2 + ex3,
            annotations=[
                SequenceAnnotation(
                    label="Iso_Long",
                    category="mRNA",
                    strand="+",
                    segments=[(1, 40), (161, 210), (331, 370)],
                ),
                SequenceAnnotation(
                    label="Iso_Short",
                    category="mRNA",
                    strand="+",
                    segments=[(1, 40), (331, 370)],
                ),
                SequenceAnnotation(
                    label="Iso_Rev",
                    category="transcript",
                    strand="-",
                    segments=[(1, 40), (331, 370)],
                ),
            ],
        )

        isoforms = extract_spliced_isoforms(g_rec)
        self.assertEqual([i.name for i in isoforms], ["Iso_Long", "Iso_Short", "Iso_Rev"])
        self.assertEqual([len(i) for i in isoforms], [130, 80, 80])
        self.assertEqual(isoforms[2].ungapped_sequence_str, reverse_complement(ex1 + ex3))

        pset = PrimerSet("Ex1_3", (Primer("F", ex1[:20]), Primer("R", reverse_complement(ex3[-20:]))))
        res = simulate_spliced_pcr(pset, genomic_record=g_rec)
        self.assertEqual([a.length for a in res["gDNA"]], [370])
        self.assertEqual([a.length for a in res["mRNA / cDNA"]], [130, 80, 80])

        # Direct cDNA collection without genomic template
        res_cdna = simulate_spliced_pcr(pset, cdna_records=isoforms[:2])
        self.assertNotIn("gDNA", res_cdna)
        self.assertEqual([a.length for a in res_cdna["mRNA / cDNA"]], [130, 80])

    def test_primer_extraction_helpers(self) -> None:
        f_seq = "ATGCTAGCTGATCGATGCTA"
        r_plus = "CCTGAAGGTTCCAGTGGATC"
        rec = SequenceRecord.from_str(
            "T_ann",
            "AAAA" + f_seq + "TTTT" + r_plus + "GGGG",
            annotations=[
                SequenceAnnotation(
                    label="PF",
                    start=5,
                    end=24,
                    category="Primer site",
                    strand="+",
                    tail_5prime="GAATTC",
                ),
                SequenceAnnotation(
                    label="PR",
                    start=29,
                    end=48,
                    category="Primer",
                    strand="-",
                ),
            ],
        )
        primers = extract_primers_from_annotations(rec)
        self.assertEqual(len(primers), 2)
        self.assertEqual(primers[0].name, "PF")
        self.assertEqual(primers[0].tail_5prime, "GAATTC")
        self.assertEqual(primers[1].sequence, reverse_complement(r_plus))

        p = primer_from_record(SequenceRecord.from_str("P_win", "atg-cta-gct-gat-cga-tgc-ta"))
        self.assertEqual(p.name, "P_win")
        self.assertEqual(p.sequence, "ATGCTAGCTGATCGATGCTA")


if __name__ == "__main__":
    unittest.main()
