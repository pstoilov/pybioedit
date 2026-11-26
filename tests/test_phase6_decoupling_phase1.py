"""Tests for Phase 1 decoupling: zero tkinter imports outside ui/, portable keybindings, and core exports."""

from __future__ import annotations

import ast
from pathlib import Path
import unittest

from pybioedit.config import (
    DEFAULT_KEYBINDINGS,
    portable_to_tk_shortcut,
    tk_shortcut_to_portable,
)
from pybioedit.io import render_plasmid_map_svg
from pybioedit.models import SequenceRecord
from pybioedit.tools import BlastHspDetail, format_blast_hsp_alignment


class TestDecouplingPhase1(unittest.TestCase):
    def test_zero_tkinter_imports_outside_ui_package(self) -> None:
        pkg_root = Path(__file__).resolve().parents[1] / "src" / "pybioedit"
        offenders: list[str] = []
        for py_file in sorted(pkg_root.rglob("*.py")):
            rel = py_file.relative_to(pkg_root).as_posix()
            if rel.startswith("ui/"):
                continue
            tree = ast.parse(py_file.read_text(encoding="utf-8"), filename=rel)
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    for alias in node.names:
                        if "tkinter" in alias.name:
                            offenders.append(f"{rel}:{alias.name}")
                elif isinstance(node, ast.ImportFrom):
                    mod = node.module or ""
                    if "tkinter" in mod:
                        offenders.append(f"{rel}:{mod}")
        self.assertEqual(offenders, [], f"Found tkinter imports outside ui/: {offenders}")

    def test_portable_shortcut_roundtrip_for_all_default_keybindings(self) -> None:
        for action_id, tk_seq in DEFAULT_KEYBINDINGS.items():
            portable = tk_shortcut_to_portable(tk_seq)
            self.assertTrue(portable, f"Empty portable shortcut for {action_id}")
            roundtrip = portable_to_tk_shortcut(portable)
            self.assertEqual(roundtrip, tk_seq, f"Mismatch for {action_id}: {tk_seq} -> {portable} -> {roundtrip}")

    def test_plasmid_svg_and_blast_alignment_formatter_available_without_ui(self) -> None:
        rec = SequenceRecord.from_str("pTest", "GAATTC" + "ACGT" * 20, topology="circular")
        svg = render_plasmid_map_svg(rec, map_mode="circular", cutter_mode="unique")
        self.assertIn("<svg ", svg)

        hsp = BlastHspDetail(
            query_name="Q1",
            hit_id="H1",
            hit_accession="NM_001",
            hit_def="Test hit",
            q_from=1,
            q_to=10,
            h_from=11,
            h_to=20,
            strand="+",
            identity=10,
            align_len=10,
            pct_identity=100.0,
            evalue=1e-5,
            bit_score=40.0,
            qseq="ACGTACGTAC",
            midline="||||||||||",
            hseq="ACGTACGTAC",
        )
        txt = format_blast_hsp_alignment(hsp)
        self.assertIn("Query", txt)
        self.assertIn("Sbjct", txt)


if __name__ == "__main__":
    unittest.main()
