"""Unit tests for the pure-Python Virtual PCR engine (models/pcr.py)."""

from __future__ import annotations

import ast
import unittest
from pathlib import Path

from pybioedit.io.alignment_io import parse_genbank
from pybioedit.io.registry import parse_snapgene_bytes
from pybioedit.models.pcr import (
    Primer,
    PrimerSet,
    amplicons_to_gel_lanes,
    build_standard_genotyping_samples,
    deduplicate_amplicons,
    extract_primer_sets_from_annotations,
    extract_primers_from_annotations,
    extract_spliced_isoforms,
    primer_from_record,
    reverse_complement,
    simulate_genotyping_pcr,
    simulate_nested_pcr,
    simulate_overlap_pcr,
    simulate_pcr_reaction,
    simulate_simple_pcr,
    simulate_spliced_pcr,
    stitch_overlapping_templates,
)
from pybioedit.models.sequence import SequenceAnnotation, SequenceRecord
from pybioedit.models.splicing import extract_spliced_isoforms as extract_spliced_from_common


class TestPcrEngine(unittest.TestCase):
    def test_pcr_and_splicing_modules_have_zero_qt_imports(self) -> None:
        self.assertIs(extract_spliced_isoforms, extract_spliced_from_common)
        models_dir = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "models"
        for fname in ("pcr.py", "splicing.py"):
            mod_path = models_dir / fname
            tree = ast.parse(mod_path.read_text(encoding="utf-8"), filename=str(mod_path))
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

    def test_simple_pcr_separate_lanes_for_primer_sets_and_pairs_plus_3primer_multiplex(self) -> None:
        f1 = "ATGCTAGCTGATCGATGCTA"
        r1 = "CCTGAAGGTTCCAGTGGATC"
        f2 = "GGAATTCCAGTCGATCCGTA"
        r2 = "TTGCAAGGCTTAGCCTGGAC"
        r3 = "CGTACGTTAGCCGTAAGCTT"

        seq = (
            f1
            + ("A" * 60)
            + r1
            + ("C" * 30)
            + r3
            + ("G" * 50)
            + f2
            + ("T" * 120)
            + r2
        )
        tpl = SequenceRecord.from_str(
            "PlasmidX",
            seq,
            annotations=[
                SequenceAnnotation(
                    label="PlasmidX_P1_F", start=1, end=20, category="Primer site", strand="+", notes="[Set#1]"
                ),
                SequenceAnnotation(
                    label="PlasmidX_P1_R", start=81, end=100, category="Primer site", strand="-", notes="[Set#1]"
                ),
                SequenceAnnotation(
                    label="PlasmidX_P2_F", start=201, end=220, category="Primer site", strand="+", notes="[Set#2]"
                ),
                SequenceAnnotation(
                    label="PlasmidX_P2_R", start=341, end=360, category="Primer site", strand="-", notes="[Set#2]"
                ),
            ],
        )

        # Auto-grouped Primer3 sets produce separate lanes on the same template
        ann_sets = extract_primer_sets_from_annotations(tpl)
        self.assertEqual([ps.name for ps in ann_sets], ["Set 1", "Set 2"])
        self.assertEqual([len(ps.primers) for ps in ann_sets], [2, 2])

        lane_specs = simulate_simple_pcr(tpl, ann_sets)
        lanes = amplicons_to_gel_lanes(lane_specs)
        self.assertEqual([l.name for l in lanes[1:]], ["Set 1", "Set 2"])
        self.assertEqual([l.group_label for l in lanes[1:]], ["PlasmidX", "PlasmidX"])
        self.assertEqual([b.size for b in lanes[1].bands], [100])
        self.assertEqual([b.size for b in lanes[2].bands], [160])

        # 3-primer semi-nested mix (F1+R1=100 bp nested inside F1+R3=150 bp):
        # only the shortest dominant product (100 bp) appears on the gel; the larger
        # nested product (150 bp) is flagged and preserved in lane.meta["suppressed_amplicons"].
        multi_set = PrimerSet(
            "3-Primer Mix",
            (Primer("F1", f1), Primer("R1", reverse_complement(r1)), Primer("R3", reverse_complement(r3))),
        )
        multi_specs = simulate_simple_pcr(tpl, [multi_set], split_pairs=False)
        multi_lanes = amplicons_to_gel_lanes(multi_specs)
        self.assertEqual(len(multi_lanes), 2)  # Ladder + 1 multiplex lane
        self.assertEqual([int(b.size) for b in multi_lanes[1].bands], [100])
        suppressed = multi_lanes[1].meta.get("suppressed_amplicons", [])
        self.assertEqual([a.length for a in suppressed], [150])
        self.assertIn("100 bp", suppressed[0].suppressed_by)

        # Non-overlapping 4-primer multiplex set keeps BOTH bands on the gel (not nested)
        non_overlap_set = PrimerSet(
            "4-Primer Multiplex",
            (
                Primer("F1", f1),
                Primer("R1", reverse_complement(r1)),
                Primer("F2", f2),
                Primer("R2", reverse_complement(r2)),
            ),
        )
        no_ov_lanes = amplicons_to_gel_lanes(simulate_simple_pcr(tpl, [non_overlap_set], split_pairs=False))
        # F1+R2 (360 bp) contains both F1+R1 (100 bp) and F2+R2 (160 bp), so F1+R2 is suppressed
        # while the two non-overlapping short products (100 bp and 160 bp) BOTH remain on the gel!
        self.assertEqual(sorted(int(b.size) for b in no_ov_lanes[1].bands), [100, 160])
        self.assertEqual([a.length for a in no_ov_lanes[1].meta.get("suppressed_amplicons", [])], [360])

        # split_pairs=True puts distinct (fwd, rev) pairs in separate lanes
        split_specs = simulate_simple_pcr(tpl, [multi_set], split_pairs=True)
        split_lanes = amplicons_to_gel_lanes(split_specs)
        self.assertEqual([l.name for l in split_lanes[1:]], ["F1 / R3", "F1 / R1"])
        self.assertEqual([int(split_lanes[1].bands[0].size), int(split_lanes[2].bands[0].size)], [150, 100])

    def test_rt_pcr_splices_introns_per_cds_mrna_ucsc_genbank_intron_and_snapgene(self) -> None:
        ex1 = "ATGCTAGCTGATCGATGCTA" + ("A" * 20)
        in1 = "G" * 150
        ex2 = "C" * 50
        in2 = "T" * 150
        ex3 = ("A" * 20) + "CCTGAAGGTTCCAGTGGATC"
        genomic_seq = ex1 + in1 + ex2 + in2 + ex3  # 430 bp total
        pset = PrimerSet("RT", (Primer("F", ex1[:20]), Primer("R", reverse_complement(ex3[-20:]))))

        # 1. UCSC / Ensembl style multi-segment category="Exon" annotations
        ucsc_rec = SequenceRecord.from_str(
            "UCSC_Gene",
            genomic_seq,
            annotations=[
                SequenceAnnotation(
                    label="NM_long",
                    name="NM_long",
                    category="Exon",
                    strand="+",
                    segments=[(1, 40), (191, 240), (391, 430)],
                    source_track="ncbiRefSeq",
                ),
                SequenceAnnotation(
                    label="NM_short",
                    name="NM_short",
                    category="Exon",
                    strand="+",
                    segments=[(1, 40), (391, 430)],
                    source_track="ncbiRefSeq",
                ),
            ],
        )
        ucsc_isos = extract_spliced_isoforms(ucsc_rec)
        self.assertEqual([(i.name, len(i)) for i in ucsc_isos], [("NM_long", 130), ("NM_short", 80)])
        ucsc_res = simulate_spliced_pcr(pset, genomic_record=ucsc_rec, separate_isoform_lanes=True)
        self.assertEqual(list(ucsc_res.keys()), ["gDNA", "NM_long", "NM_short"])
        self.assertEqual([a.length for a in ucsc_res["gDNA"]], [430])
        self.assertEqual([a.length for a in ucsc_res["NM_long"]], [130])
        self.assertEqual([a.length for a in ucsc_res["NM_short"]], [80])

        # 2. Single-span CDS + explicit Intron annotations
        intron_rec = SequenceRecord.from_str(
            "Intron_Annotated",
            genomic_seq,
            annotations=[
                SequenceAnnotation(label="Gene_CDS", category="CDS", strand="+", start=1, end=430),
                SequenceAnnotation(label="Intron1", category="Intron", strand="+", start=41, end=190),
                SequenceAnnotation(label="Intron2", category="Intron", strand="+", start=241, end=390),
            ],
        )
        intron_isos = extract_spliced_isoforms(intron_rec)
        self.assertEqual([(i.name, len(i)) for i in intron_isos], [("Gene_CDS", 130)])
        intron_res = simulate_spliced_pcr(pset, genomic_record=intron_rec)
        self.assertEqual([a.length for a in intron_res["gDNA"]], [430])
        self.assertEqual([a.length for a in intron_res["mRNA / cDNA"]], [130])

        # 3. Single-span mRNA + separated single-segment Exon annotations
        exon_gap_rec = SequenceRecord.from_str(
            "Exon_Annotated",
            genomic_seq,
            annotations=[
                SequenceAnnotation(label="Gene_mRNA", category="mRNA", strand="+", start=1, end=430),
                SequenceAnnotation(label="Exon1", category="Exon", strand="+", start=1, end=40),
                SequenceAnnotation(label="Exon2", category="Exon", strand="+", start=191, end=240),
                SequenceAnnotation(label="Exon3", category="Exon", strand="+", start=391, end=430),
            ],
        )
        exon_gap_isos = extract_spliced_isoforms(exon_gap_rec)
        self.assertEqual([(i.name, len(i)) for i in exon_gap_isos], [("Gene_mRNA", 130)])

        # 4. GenBank with mRNA + CDS sharing /gene + /standard_name + /transcript_id
        gb_text = (
            "LOCUS       NG_MSI1                  430 bp    DNA     linear   PRI 28-DEC-2026\n"
            "DEFINITION  Test genomic gene.\n"
            "FEATURES             Location/Qualifiers\n"
            "     mRNA            join(1..40,191..240,391..430)\n"
            '                     /gene="MSI1"\n'
            '                     /standard_name="MSI1_variant_1"\n'
            '                     /transcript_id="NM_001.1"\n'
            "     CDS             join(1..40,391..430)\n"
            '                     /gene="MSI1"\n'
            '                     /protein_id="NP_002.1"\n'
            f"ORIGIN\n        1 {genomic_seq.lower()}\n//\n"
        )
        gb_rec = parse_genbank(gb_text)[0]
        gb_isos = extract_spliced_isoforms(gb_rec)
        self.assertEqual(
            [(i.name, len(i)) for i in gb_isos],
            [("MSI1 (NM_001.1)", 130), ("MSI1 (NP_002.1)", 80)],
        )
        gb_res = simulate_spliced_pcr(pset, genomic_record=gb_rec, include_gdna=False)
        self.assertNotIn("gDNA", gb_res)
        self.assertEqual([a.length for a in gb_res["mRNA / cDNA"]], [130, 80])

        # 5. SnapGene binary packet with type="gap" intron segments skipped
        import struct

        xml = (
            b'<Features nextValidID="2">'
            b'<Feature name="SplicedCDS" type="CDS" directionality="1">'
            b'<Segment range="1-40" color="#1565c0" type="standard"/>'
            b'<Segment range="41-190" color="#cccccc" type="gap"/>'
            b'<Segment range="191-240" color="#1565c0" type="standard"/>'
            b'<Segment range="241-390" color="#cccccc" type="gap"/>'
            b'<Segment range="391-430" color="#1565c0" type="standard"/>'
            b"</Feature></Features>"
        )
        cookie = b"SnapGene" + struct.pack(">HHH", 1, 15, 2)
        dna_pkt = bytes([0x02]) + genomic_seq.encode("ascii")
        raw_dna = (
            b"\x09" + struct.pack(">I", len(cookie)) + cookie
            + b"\x00" + struct.pack(">I", len(dna_pkt)) + dna_pkt
            + b"\x0a" + struct.pack(">I", len(xml)) + xml
        )
        sg_rec = parse_snapgene_bytes(raw_dna, fallback_name="SG_Gene")[0]
        sg_isos = extract_spliced_isoforms(sg_rec)
        self.assertEqual([(i.name, len(i)) for i in sg_isos], [("SplicedCDS", 130)])

    def test_annotated_primers_reverse_complement_downstream_when_strand_missing_or_plus(self) -> None:
        ex1 = "ATGCTAGCTGATCGATGCTA" + ("A" * 20)
        in1 = "G" * 150
        ex2 = "C" * 50
        in2 = "T" * 150
        ex3 = ("A" * 20) + "CCTGAAGGTTCCAGTGGATC"
        genomic_seq = ex1 + in1 + ex2 + in2 + ex3  # 430 bp

        # Case 1: Both annotated primers left on default '+' strand (e.g., manual Add Feature)
        g_plus = SequenceRecord.from_str(
            "G_DefaultPlus",
            genomic_seq,
            annotations=[
                SequenceAnnotation(
                    label="Iso1",
                    category="mRNA",
                    strand="+",
                    segments=[(1, 40), (191, 240), (391, 430)],
                ),
                SequenceAnnotation(label="Ex1_P", category="Primer", strand="+", start=1, end=20),
                SequenceAnnotation(label="Ex3_P", category="Primer", strand="+", start=411, end=430),
            ],
        )
        psets = extract_primer_sets_from_annotations(g_plus)
        self.assertEqual(len(psets), 1)
        self.assertEqual(psets[0].primers[0].sequence, ex1[:20])
        self.assertEqual(psets[0].primers[1].sequence, reverse_complement(ex3[-20:]))

        res = simulate_spliced_pcr(psets[0], genomic_record=g_plus)
        self.assertEqual([a.length for a in res["gDNA"]], [430])
        self.assertEqual([a.length for a in res["mRNA / cDNA"]], [130])

        # Case 2: 3-primer annotated set where reverse primer is named *_R with unstranded '*'
        f_mid = "GGAATTCCAGTCGATCCGTA"
        g_3p = SequenceRecord.from_str(
            "G_3Primer",
            ex1 + in1 + f_mid + ("C" * 30) + in2 + ex3,
            annotations=[
                SequenceAnnotation(
                    label="Iso_RevStrand",
                    category="CDS",
                    strand="-",
                    segments=[(1, 40), (191, 240), (391, 430)],
                ),
                SequenceAnnotation(label="Ex1_F", category="Primer", strand=None, start=1, end=20),
                SequenceAnnotation(label="Ex2_F", category="Primer", strand=None, start=191, end=210),
                SequenceAnnotation(label="Ex3_R", category="Primer", strand=None, start=411, end=430),
            ],
        )
        psets_3 = extract_primer_sets_from_annotations(g_3p)
        self.assertEqual(psets_3[0].primers[2].sequence, reverse_complement(ex3[-20:]))
        res_3 = simulate_spliced_pcr(psets_3[0], genomic_record=g_3p)
        self.assertEqual(sorted(a.length for a in res_3["mRNA / cDNA"]), [90, 130])


if __name__ == "__main__":
    unittest.main()
