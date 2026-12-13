"""Unit tests for local ViennaRNA integration (RNAfold, RNAalifold, RNAcofold, RNAplot)."""

from __future__ import annotations

import os
import stat
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from pybioedit.config.keybindings import ACTION_GROUPS, ACTION_LABELS
from pybioedit.config.preferences import EXTERNAL_TOOL_KEYS, UserPreferences
from pybioedit.models import SequenceRecord
from pybioedit.tools import create_default_tool_registry
from pybioedit.tools.base import ToolJobSpec
from pybioedit.tools.vienna_rna import (
    ViennaRnaTool,
    detect_viennarna_installation,
    extract_stems_from_pairs,
    find_viennarna_executable,
    parse_dot_bracket_pairs,
    RNAPLOT_LAYOUTS,
    RnaFoldOptions,
    parse_rnafold_stdout,
    plot_rna_structure,
    run_rnaplot_svg,
    sanitize_rna_sequence,
    sanitize_rnaplot_svg,
    stems_to_annotations,
)

SAMPLE_RNAFOLD_PF_OUT = """>hairpin
GGGAAACCC
(((...))) ( -2.40)
(((...))) [ -2.55]
(((...))) { -2.40 d=0.12}
 frequency of mfe structure in ensemble 0.784512; ensemble diversity 0.24
"""

SAMPLE_ALIFOLD_OUT = """GGGAAACCC
(((...))) ( -5.10 = -3.20 + -1.90 )
"""

SAMPLE_COFOLD_OUT = """>s1&s2
GGGG&CCCC
((((&)))) ( -6.50)
"""


def _make_dummy_exe(path: Path) -> Path:
    path.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    if os.name != "nt":
        path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


class TestViennaRnaIntegration(unittest.TestCase):
    def test_sanitize_rna_sequence(self) -> None:
        self.assertEqual(sanitize_rna_sequence("atg-c.t"), "ATGCT")
        self.assertEqual(sanitize_rna_sequence("atg-c.t", keep_gaps=True), "ATG-C-T")

    def test_parse_rnafold_pf_output_and_stems(self) -> None:
        out = parse_rnafold_stdout(SAMPLE_RNAFOLD_PF_OUT, mode="fold")
        self.assertEqual(out.sequence, "GGGAAACCC")
        self.assertEqual(out.mfe_structure, "(((...)))")
        self.assertAlmostEqual(out.mfe_kcal_mol or 0.0, -2.40)
        self.assertAlmostEqual(out.ensemble_kcal_mol or 0.0, -2.55)
        self.assertAlmostEqual(out.centroid_kcal_mol or 0.0, -2.40)
        self.assertAlmostEqual(out.centroid_distance or 0.0, 0.12)
        self.assertAlmostEqual(out.mfe_frequency or 0.0, 0.784512)
        self.assertAlmostEqual(out.ensemble_diversity or 0.0, 0.24)
        self.assertEqual(len(out.base_pairs), 3)
        self.assertEqual((out.base_pairs[0].i, out.base_pairs[0].j, out.base_pairs[0].pair_type), (1, 9, "WC"))
        self.assertEqual(len(out.stems), 1)
        self.assertEqual(out.stems[0].length, 3)

        anns = stems_to_annotations(out.stems)
        self.assertEqual(len(anns), 2)
        self.assertEqual((anns[0].start, anns[0].end, anns[0].strand), (1, 3, "+"))
        self.assertEqual((anns[1].start, anns[1].end, anns[1].strand), (7, 9, "-"))

    def test_parse_alifold_and_cofold(self) -> None:
        ali = parse_rnafold_stdout(SAMPLE_ALIFOLD_OUT, mode="alifold")
        self.assertEqual(ali.mfe_structure, "(((...)))")
        self.assertAlmostEqual(ali.mfe_kcal_mol or 0.0, -5.10)

        co = parse_rnafold_stdout(SAMPLE_COFOLD_OUT, mode="cofold")
        self.assertEqual(co.sequence, "GGGG&CCCC")
        self.assertEqual(co.mfe_structure, "((((&))))")
        self.assertAlmostEqual(co.mfe_kcal_mol or 0.0, -6.50)
        self.assertEqual(len(co.base_pairs), 4)

    def test_gu_wobble_pair_classification(self) -> None:
        pairs = parse_dot_bracket_pairs("GGUU", "(())")
        self.assertEqual(len(pairs), 2)
        self.assertTrue(all(p.pair_type == "GU" for p in pairs))
        stems = extract_stems_from_pairs(pairs, min_length=2)
        self.assertEqual(len(stems), 1)

    def test_discovery_from_folder_and_sibling_executable(self) -> None:
        suffix = ".exe" if os.name == "nt" else ""
        with tempfile.TemporaryDirectory() as tmp:
            vdir = Path(tmp) / "ViennaRNA"
            vdir.mkdir()
            fold_exe = _make_dummy_exe(vdir / f"RNAfold{suffix}")
            ali_exe = _make_dummy_exe(vdir / f"RNAalifold{suffix}")
            co_exe = _make_dummy_exe(vdir / f"RNAcofold{suffix}")
            plot_exe = _make_dummy_exe(vdir / f"RNAplot{suffix}")

            # Configuring the folder resolves all four binaries
            found_dir = detect_viennarna_installation(str(vdir))
            self.assertEqual(Path(found_dir["RNAfold"]).resolve(), fold_exe.resolve())
            self.assertEqual(Path(found_dir["RNAalifold"]).resolve(), ali_exe.resolve())
            self.assertEqual(Path(found_dir["RNAcofold"]).resolve(), co_exe.resolve())
            self.assertEqual(Path(found_dir["RNAplot"]).resolve(), plot_exe.resolve())

            # Configuring RNAfold directly still resolves sibling binaries
            self.assertEqual(
                Path(find_viennarna_executable("RNAalifold", configured_path=str(fold_exe))).resolve(),
                ali_exe.resolve(),
            )
            self.assertEqual(
                Path(find_viennarna_executable("RNAplot", configured_path=str(fold_exe))).resolve(),
                plot_exe.resolve(),
            )

    def test_tool_run_mocked_fold_with_circ_and_svg(self) -> None:
        rec = SequenceRecord.from_str("Hairpin1", "GGGAAACCC", topology="circular")
        spec = ToolJobSpec(
            tool_id="viennarna",
            records=[rec],
            params={
                "mode": "fold",
                "temperature": 37.0,
                "circular": True,
                "partition_function": True,
                "executable_override": "/fake/RNAfold",
                "rnaplot_override": "/fake/RNAplot",
            },
        )
        captured_cmds: list[list[str]] = []

        def fake_subproc(cmd, cwd=None, stdin_text=None, cancel_event=None, timeout_sec=60.0):
            captured_cmds.append(list(cmd))
            if "RNAplot" in cmd[0]:
                Path(cwd, "pybioedit_rna_ss.svg").write_text("<svg><circle r='5'/></svg>", encoding="utf-8")
                return 0, "", ""
            return 0, SAMPLE_RNAFOLD_PF_OUT, ""

        with patch("pybioedit.tools.vienna_rna.run_cancellable_subprocess", side_effect=fake_subproc):
            res = ViennaRnaTool().run(spec)

        self.assertTrue(res.success)
        self.assertIn("--circ", captured_cmds[0])
        self.assertIn("-p", captured_cmds[0])
        out = res.metadata["rna_output"]
        self.assertIn("<svg>", out.svg_content)
        self.assertEqual(len(res.tabular_rows), 3)

    def test_preferences_registry_shortcuts_and_docs_wiring(self) -> None:
        self.assertIn("viennarna", EXTERNAL_TOOL_KEYS)
        prefs = UserPreferences.from_dict({"tool_paths": {"viennarna": "/opt/viennarna/bin"}})
        self.assertEqual(prefs.get_tool_path("viennarna"), "/opt/viennarna/bin")

        reg = create_default_tool_registry()
        self.assertIsNotNone(reg.get("viennarna"))

        self.assertIn("tool.viennarna", ACTION_LABELS)
        grouped = [aid for _g, ids in ACTION_GROUPS for aid in ids]
        self.assertIn("tool.viennarna", grouped)

        repo_root = Path(__file__).resolve().parents[1]
        manual = (repo_root / "docs/USER_MANUAL.md").read_text(encoding="utf-8")
        self.assertIn("Installing & Configuring ViennaRNA", manual)
        self.assertIn("External Tools & APIs", manual)


    def test_rnaplot_passes_layout_flag_and_supports_alifold_and_cofold(self) -> None:
        s1 = SequenceRecord.from_str("S1", "GGGG")
        s2 = SequenceRecord.from_str("S2", "CCCC")
        spec = ToolJobSpec(
            tool_id="viennarna",
            records=[s1, s2],
            params={
                "mode": "cofold",
                "layout_type": 2,
                "executable_override": "/fake/RNAcofold",
                "rnaplot_override": "/fake/RNAplot",
            },
        )
        plot_cmds: list[tuple[list[str], str]] = []

        def fake_subproc(cmd, cwd=None, stdin_text=None, cancel_event=None, timeout_sec=60.0):
            if "RNAplot" in cmd[0]:
                plot_cmds.append((list(cmd), stdin_text or ""))
                # Simulate an RNAplot build that rejects '&' and succeeds once '&' is stripped
                if "&" in (stdin_text or ""):
                    return 1, "", "Invalid character '&' in structure"
                Path(cwd, "pybioedit_rna_ss.svg").write_text("<svg><g/></svg>", encoding="utf-8")
                return 0, "", ""
            return 0, SAMPLE_COFOLD_OUT, ""

        with patch("pybioedit.tools.vienna_rna.run_cancellable_subprocess", side_effect=fake_subproc):
            res = ViennaRnaTool().run(spec)

        self.assertTrue(res.success)
        out = res.metadata["rna_output"]
        self.assertEqual(out.plot_layout, 2)
        self.assertIn("<svg>", out.svg_content)
        self.assertEqual(out.rnaplot_error, "")
        self.assertTrue(any("-t" in cmd and "2" in cmd for cmd, _ in plot_cmds))

    def test_plot_rna_structure_standalone_and_flag_fallback(self) -> None:
        seen_cmds: list[list[str]] = []

        def fake_subproc(cmd, cwd=None, stdin_text=None, cancel_event=None, timeout_sec=60.0):
            seen_cmds.append(list(cmd))
            if "-o" in cmd:
                Path(cwd, "rna.svg").write_text("<svg id='legacy'/>", encoding="utf-8")
                return 0, "", ""
            return 1, "", "unrecognized option"

        with patch("pybioedit.tools.vienna_rna.run_cancellable_subprocess", side_effect=fake_subproc):
            svg, exe, err = plot_rna_structure(
                "GGGAAACCC",
                "(((...)))",
                layout_type=3,
                rnaplot_override="/fake/RNAplot",
            )

        self.assertEqual(exe, "/fake/RNAplot")
        self.assertEqual(err, "")
        self.assertIn("legacy", svg)
        self.assertGreaterEqual(len(RNAPLOT_LAYOUTS), 5)
        self.assertTrue(any("-o" in c and "-t" in c and "3" in c for c in seen_cmds))

    def test_cofold_rnaplot_escapes_bare_ampersand_in_svg_xml(self) -> None:
        raw_bad_svg = "<svg xmlns='http://www.w3.org/2000/svg'><title>S1&S2</title><text>&</text></svg>"
        clean_svg, err = sanitize_rnaplot_svg(raw_bad_svg)
        self.assertEqual(err, "")
        self.assertIn("<title>S1&amp;S2</title>", clean_svg)
        self.assertIn("<text>&amp;</text>", clean_svg)

        s1 = SequenceRecord.from_str("S1", "GGGG")
        s2 = SequenceRecord.from_str("S2", "CCCC")
        spec = ToolJobSpec(
            tool_id="viennarna",
            records=[s1, s2],
            params={
                "mode": "cofold",
                "executable_override": "/fake/RNAcofold",
                "rnaplot_override": "/fake/RNAplot",
            },
        )

        def fake_subproc(cmd, cwd=None, stdin_text=None, cancel_event=None, timeout_sec=60.0):
            if "RNAplot" in cmd[0]:
                Path(cwd, "pybioedit_rna_ss.svg").write_text(raw_bad_svg, encoding="utf-8")
                return 0, "", ""
            return 0, SAMPLE_COFOLD_OUT, ""

        with patch("pybioedit.tools.vienna_rna.run_cancellable_subprocess", side_effect=fake_subproc):
            res = ViennaRnaTool().run(spec)

        self.assertTrue(res.success)
        out = res.metadata["rna_output"]
        self.assertEqual(out.rnaplot_error, "")
        self.assertIn("&amp;", out.svg_content)

    def test_cofold_rnaplot_falls_back_when_amp_svg_is_unparseable_xml(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            def fake_subproc(cmd, cwd=None, stdin_text=None, cancel_event=None, timeout_sec=60.0):
                if "&" in (stdin_text or ""):
                    Path(cwd, "bad.svg").write_text("<svg><unclosed>", encoding="utf-8")
                    return 0, "", ""
                Path(cwd, "good.svg").write_text("<svg><line x1='0' y1='0' x2='10' y2='10'/></svg>", encoding="utf-8")
                return 0, "", ""

            with patch("pybioedit.tools.vienna_rna.run_cancellable_subprocess", side_effect=fake_subproc):
                svg, err = run_rnaplot_svg("/fake/RNAplot", "GGGG&CCCC", "((((&))))", Path(tmp))

        self.assertEqual(err, "")
        self.assertIn("<line", svg)

    def test_rna_fold_options_build_cli_args_across_all_modes(self) -> None:
        # 1. RNAfold with full thermo, MEA, salt, constraint, and extra args
        opts_fold = RnaFoldOptions(
            mode="fold",
            temperature=25.0,
            circular=True,
            salt=0.5,
            dangle=3,
            no_lonely_pairs=True,
            no_gu=True,
            no_closing_gu=True,
            no_tetra=True,
            gquad=True,
            max_bp_span=150,
            param_file="/tmp/rna_turner2004.par",
            mea=True,
            mea_gamma=2.5,
            beta_scale=1.2,
            constraint="(((...)))",
            enforce_constraint=True,
            extra_args="--noconv",
        )
        cmd_fold = opts_fold.build_cli_args("RNAfold")
        for flag in (
            "--noPS", "-T", "25.00", "-d", "3", "--salt", "0.5", "--circ",
            "--noLP", "--noGU", "--noClosingGU", "--noTetra", "-g",
            "--maxBPspan", "150", "-P", "/tmp/rna_turner2004.par",
            "-p", "--MEA=2.5", "--betaScale", "1.2", "-C", "--enforceConstraint", "--noconv",
        ):
            self.assertIn(flag, cmd_fold)

        # 2. RNAalifold includes covariance flags and omits fold-only -g
        opts_ali = RnaFoldOptions(
            mode="alifold",
            gquad=True,
            alifold_cfactor=1.5,
            alifold_nfactor=0.8,
            alifold_ribosum=True,
            alifold_old=True,
        )
        cmd_ali = opts_ali.build_cli_args("RNAalifold")
        self.assertNotIn("-g", cmd_ali)
        for flag in ("--cfactor", "1.5", "--nfactor", "0.8", "--ribosum_scoring", "--old"):
            self.assertIn(flag, cmd_ali)

        # 3. RNAcofold includes -a and -c (and implies -p)
        opts_co = RnaFoldOptions(
            mode="cofold",
            cofold_all_pf=True,
            cofold_concentrations=True,
        )
        cmd_co = opts_co.build_cli_args("RNAcofold")
        for flag in ("-p", "-a", "-c"):
            self.assertIn(flag, cmd_co)

        # Round-trip to_params / from_params
        rt = RnaFoldOptions.from_params(opts_fold.to_params())
        self.assertEqual(rt.build_cli_args("RNAfold"), cmd_fold)

    def test_tool_run_passes_constraint_line_on_stdin(self) -> None:
        rec = SequenceRecord.from_str("Hairpin1", "GGGAAACCC")
        opts = RnaFoldOptions(mode="fold", constraint="(((...)))", enforce_constraint=True)
        params = {
            **opts.to_params(),
            "executable_override": "/fake/RNAfold",
            "rnaplot_override": "",
        }
        seen_stdin: list[str] = []

        def fake_subproc(cmd, cwd=None, stdin_text=None, cancel_event=None, timeout_sec=60.0):
            seen_stdin.append(stdin_text or "")
            return 0, SAMPLE_RNAFOLD_PF_OUT, ""

        with patch("pybioedit.tools.vienna_rna.run_cancellable_subprocess", side_effect=fake_subproc):
            res = ViennaRnaTool().run(ToolJobSpec(tool_id="viennarna", records=[rec], params=params))

        self.assertTrue(res.success)
        self.assertIn("(((...)))", seen_stdin[0])

if __name__ == "__main__":
    unittest.main()
