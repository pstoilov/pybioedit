"""Comprehensive Phase 1 verification tests for PyBioEdit."""

from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

from pybioedit.aligners import find_aligner_executable
from pybioedit.config import (
    DEFAULT_KEYBINDINGS,
    UserPreferences,
    detect_shortcut_conflicts,
    format_shortcut_display,
    load_preferences,
    save_preferences,
    validate_tk_shortcut,
)
from pybioedit.io import (
    detect_file_format,
    format_embl,
    format_fastq,
    format_genbank,
    format_nexus,
    format_snapgene_bytes,
    format_stockholm,
    parse_embl,
    parse_fastq,
    parse_genbank,
    parse_nexus,
    parse_snapgene_bytes,
    parse_stockholm,
    read_sequence_file,
    write_sequence_file,
)
from pybioedit.models import (
    SequenceAnnotation,
    SequenceRecord,
    compute_consensus,
    compute_shannon_entropy,
    find_six_frame_orfs,
)


class TestPhase1ModelsAndTopology(unittest.TestCase):
    def test_circular_topology_and_origin_wrap_around(self) -> None:
        rec = SequenceRecord.from_str(
            name="pUC_Test",
            seq_str="AATTCATGCATGCATGCATG",
            topology="circular",
            methylation={"Dam"},
        )
        self.assertTrue(rec.is_circular)
        sites = rec.find_restriction_sites()
        eco_sites = [s for s in sites if s.enzyme == "EcoRI"]
        self.assertEqual(len(eco_sites), 1)
        self.assertEqual(eco_sites[0].site_start, 20)
        self.assertEqual(eco_sites[0].site_end, 5)
        self.assertEqual(eco_sites[0].overhang, "5'")

        ann = SequenceAnnotation(
            label="OriSpan",
            start=18,
            end=4,
            category="Origin of Replication",
            strand="+",
            wrap_around=True,
        )
        self.assertTrue(ann.wrap_around)
        segs = ann.resolved_segments(max_len=20)
        self.assertEqual(segs, [(18, 20), (1, 4)])

        cloned = rec.clone(new_name="pUC_Copy")
        cloned.toggle_topology()
        self.assertEqual(rec.topology, "circular")
        self.assertEqual(cloned.topology, "linear")

    def test_methylation_blocking_on_restriction_sites(self) -> None:
        rec = SequenceRecord.from_str(
            name="DamBlocked",
            seq_str="GGGTCTAGACCC",
            methylation={"Dam"},
        )
        xba = [s for s in rec.find_restriction_sites() if s.enzyme == "XbaI"]
        self.assertEqual(len(xba), 1)
        self.assertTrue(xba[0].is_methylation_blocked)

    def test_analysis_exports_compatibility(self) -> None:
        recs = [
            SequenceRecord.from_str("s1", "ATGAAATAA"),
            SequenceRecord.from_str("s2", "ATGAAGTAG"),
        ]
        cons, freqs = compute_consensus(recs)
        self.assertEqual(len(cons), 9)
        self.assertEqual(freqs[0], 1.0)
        ent = compute_shannon_entropy(recs)
        self.assertEqual(len(ent), 9)
        orfs = find_six_frame_orfs("ATG" + "GCT" * 70 + "TAA", min_nt_length=150)
        self.assertGreaterEqual(len(orfs), 1)


class TestPhase1MultiFormatRegistry(unittest.TestCase):
    def test_snapgene_dna_binary_roundtrip(self) -> None:
        ann = SequenceAnnotation(
            label="AmpR",
            name="bla",
            start=10,
            end=45,
            category="CDS",
            color="#1565c0",
            strand="+",
            notes="Ampicillin resistance",
        )
        rec = SequenceRecord.from_str(
            name="pTestPlasmid",
            seq_str="ATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG",
            annotations=[ann],
            topology="circular",
            methylation={"Dam", "Dcm"},
        )
        raw = format_snapgene_bytes(rec)
        parsed = parse_snapgene_bytes(raw, fallback_name="pTestPlasmid")
        self.assertEqual(len(parsed), 1)
        out = parsed[0]
        self.assertEqual(out.sequence_str, rec.sequence_str)
        self.assertEqual(out.topology, "circular")
        self.assertIn("Dam", out.methylation)
        self.assertIn("Dcm", out.methylation)
        self.assertEqual(len(out.annotations), 1)
        self.assertEqual(out.annotations[0].name, "bla")
        self.assertEqual(out.annotations[0].strand, "+")

    def test_embl_fastq_stockholm_nexus_genbank_roundtrip(self) -> None:
        ann = SequenceAnnotation(label="Exon1", start=1, end=12, category="exon", strand="+")
        rec = SequenceRecord.from_str(
            name="GeneX",
            seq_str="ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG",
            description="Test gene",
            annotations=[ann],
            topology="circular",
            qualities=[35] * 39,
        )

        gb_back = parse_genbank(format_genbank([rec]))
        self.assertEqual(gb_back[0].topology, "circular")
        self.assertEqual(gb_back[0].sequence_str, rec.sequence_str)

        embl_back = parse_embl(format_embl([rec]))
        self.assertEqual(embl_back[0].topology, "circular")
        self.assertEqual(embl_back[0].sequence_str, rec.sequence_str)

        fq_back = parse_fastq(format_fastq([rec]))
        self.assertEqual(fq_back[0].sequence_str, rec.sequence_str)
        self.assertEqual(fq_back[0].qualities, [35] * 39)

        sto_back = parse_stockholm(format_stockholm([rec]))
        self.assertEqual(sto_back[0].sequence_str, rec.sequence_str)

        nex_back = parse_nexus(format_nexus([rec]))
        self.assertEqual(nex_back[0].sequence_str, rec.sequence_str)

    def test_file_dispatch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            rec = SequenceRecord.from_str("Sample1", "ACGTACGTACGT", topology="circular")
            dna_path = p / "construct.dna"
            write_sequence_file(dna_path, [rec])
            self.assertEqual(detect_file_format(dna_path), "snapgene")
            loaded = read_sequence_file(dna_path)
            self.assertEqual(loaded[0].sequence_str, "ACGTACGTACGT")
            self.assertEqual(loaded[0].topology, "circular")


class TestPhase1PreferencesAndKeybindings(unittest.TestCase):
    def test_preferences_json_persistence_and_validation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            cfg_path = Path(tmp) / "preferences.json"
            prefs = UserPreferences(
                ui_theme="BioEdit Dark",
                font_family="Consolas",
                font_size=12,
                default_cell_w=16,
                default_cell_h=24,
                default_shade_mode="Identity",
                consensus_threshold=0.85,
                nuc_scheme="Dark Mode Neon",
                custom_nuc_colors={"A": ("#1e1f22", "#00ff00")},
                ncbi_email="researcher@example.org",
            )
            prefs.tool_paths["mafft"] = "/usr/local/bin/mafft"
            prefs.keybindings["seq.edit_sequence"] = "<F4>"

            save_preferences(prefs, cfg_path)
            reloaded = load_preferences(cfg_path)

            self.assertEqual(reloaded.ui_theme, "BioEdit Dark")
            self.assertEqual(reloaded.font_family, "Consolas")
            self.assertEqual(reloaded.default_cell_w, 16)
            self.assertEqual(reloaded.default_shade_mode, "Identity")
            self.assertAlmostEqual(reloaded.consensus_threshold, 0.85)
            self.assertEqual(reloaded.resolved_nuc_colors()["A"], ("#1e1f22", "#00ff00"))
            self.assertEqual(reloaded.get_tool_path("mafft"), "/usr/local/bin/mafft")
            self.assertEqual(reloaded.keybindings["seq.edit_sequence"], "<F4>")

    def test_shortcut_validation_and_conflict_detection(self) -> None:
        self.assertTrue(validate_tk_shortcut("<Control-e>"))
        self.assertTrue(validate_tk_shortcut("<F5>"))
        self.assertFalse(validate_tk_shortcut("Ctrl+E"))
        self.assertFalse(validate_tk_shortcut("<Control e>"))
        self.assertEqual(format_shortcut_display("<Control-Shift-X>"), "Ctrl+Shift+X")

        kb = dict(DEFAULT_KEYBINDINGS)
        self.assertEqual(detect_shortcut_conflicts(kb), {})
        kb["seq.new_sequence"] = kb["file.save"]
        conflicts = detect_shortcut_conflicts(kb)
        self.assertIn(kb["file.save"], conflicts)
        self.assertEqual(len(conflicts[kb["file.save"]]), 2)

    def test_custom_tool_path_resolution(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fake_bin = Path(tmp) / "custom_mafft"
            fake_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            resolved = find_aligner_executable("mafft", configured_path=str(fake_bin))
            self.assertEqual(resolved, str(fake_bin.resolve()))


if __name__ == "__main__":
    unittest.main()
