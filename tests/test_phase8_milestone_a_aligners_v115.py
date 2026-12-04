"""Tests for v115 Milestone A: MUSCLE v5 options/dialog, MAFFT options, and cleaned Tools menu."""

from __future__ import annotations

import importlib.util
import os
from pathlib import Path
import stat
import tempfile
import unittest

from pybioedit.models import SequenceRecord
from pybioedit.tools.aligners import MafftOptions, MuscleOptions, run_cli_aligner


class TestMilestoneAAlignersV115(unittest.TestCase):
    def test_muscle_v5_and_mafft_cli_arg_builders(self) -> None:
        m_default = MuscleOptions()
        self.assertEqual(
            m_default.build_v5_args("muscle", "in.fa", "out.fa"),
            ["muscle", "-align", "in.fa", "-output", "out.fa"],
        )

        m_custom = MuscleOptions(
            algorithm="super5",
            threads=4,
            perturb=7,
            perm="abc",
            consiters=5,
            refineiters=200,
        )
        args = m_custom.build_v5_args("muscle", "in.fa", "out.fa")
        self.assertEqual(
            args,
            ["muscle", "-super5", "in.fa", "-output", "out.fa", "-threads", "4", "-perturb", "7", "-perm", "abc"],
        )

        m_ppp = MuscleOptions(algorithm="align", consiters=4, refineiters=50)
        self.assertIn("-consiters", m_ppp.build_v5_args("muscle", "in.fa", "out.fa"))
        self.assertIn("-refineiters", m_ppp.build_v5_args("muscle", "in.fa", "out.fa"))

        ma_linsi = MafftOptions(strategy="linsi", threads=2)
        self.assertEqual(
            ma_linsi.build_args("mafft", "in.fa"),
            ["mafft", "--localpair", "--maxiterate", "1000", "--thread", "2", "in.fa"],
        )

    def test_run_cli_aligner_passes_muscle_v5_options(self) -> None:
        recs = [
            SequenceRecord.from_str("Seq1", "ACGTACGT"),
            SequenceRecord.from_str("Seq2", "ACGTTCGT"),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            args_log = Path(tmp) / "args.txt"
            helper_py = Path(tmp) / "mock_muscle.py"
            helper_py.write_text(
                "import shutil, sys\n"
                f"open({str(args_log)!r}, 'w').write(' '.join(sys.argv[1:]))\n"
                "args = sys.argv[1:]\n"
                "inp = args[args.index('-super5') + 1]\n"
                "out = args[args.index('-output') + 1]\n"
                "shutil.copyfile(inp, out)\n",
                encoding="utf-8",
            )
            exe = Path(tmp) / ("muscle.bat" if os.name == "nt" else "muscle")
            if os.name == "nt":
                exe.write_text(f'@echo off\npython "{helper_py}" %*\n', encoding="utf-8")
            else:
                exe.write_text(f'#!/bin/sh\nexec python3 "{helper_py}" "$@"\n', encoding="utf-8")
                exe.chmod(exe.stat().st_mode | stat.S_IEXEC)

            aligned = run_cli_aligner(
                recs,
                str(exe),
                muscle_options=MuscleOptions(algorithm="super5", threads=2, perm="acb"),
            )
            self.assertEqual(len(aligned), 2)
            logged = args_log.read_text(encoding="utf-8")
            self.assertIn("-super5", logged)
            self.assertIn("-threads 2", logged)
            self.assertIn("-perm acb", logged)

    def test_tools_menu_cleanup_and_muscle_dialog_wiring(self) -> None:
        root = Path(__file__).resolve().parents[1]
        mw_src = (root / "src" / "pybioedit" / "ui_qt" / "main_window.py").read_text(encoding="utf-8")
        self.assertIn("Align with MUSCLE v5...", mw_src)
        self.assertIn("def open_muscle_dialog", mw_src)
        self.assertNotIn("Align with Clustal Omega", mw_src)
        self.assertNotIn("Auto-Annotate Plasmid (pLannotate)", mw_src)

    def test_live_qt_muscle_dialog_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")
        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.aligner_dialog import QtMuscleAlignDialog

        app = QApplication.instance() or QApplication([])
        dlg_small = QtMuscleAlignDialog(12, executable_path="/usr/bin/muscle")
        self.assertEqual(dlg_small.alg_cb.currentData(), "align")
        dlg_small._on_run()
        self.assertIsNotNone(dlg_small.result_options)
        self.assertEqual(dlg_small.result_options.algorithm, "align")
        dlg_small.close()

        dlg_large = QtMuscleAlignDialog(250, executable_path="/usr/bin/muscle")
        self.assertEqual(dlg_large.alg_cb.currentData(), "super5")
        dlg_large.close()
        self.assertIsNotNone(app)


if __name__ == "__main__":
    unittest.main()
