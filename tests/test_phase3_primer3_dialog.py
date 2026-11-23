"""End-to-end tests for 5-tab Primer3OptionsDialog + Boulder-IO execution."""

from __future__ import annotations

import os
from pathlib import Path
import stat
import tempfile
import unittest

from pybioedit.models import SequenceRecord
from pybioedit.tools import Primer3Config, Primer3Tool, ToolJobSpec, build_boulder_io


class TestPrimer3FiveTabDialogAndExecution(unittest.TestCase):
    def test_five_tab_dialog_tabs_and_config_collection(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.ui.primer3_dialog import Primer3OptionsDialog
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")

        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        try:
            rec = SequenceRecord.from_str(
                "HBB_Region",
                "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAG" * 2,
            )
            dlg = Primer3OptionsDialog(root, records=[rec], default_row=0)
            dlg.update_idletasks()
            tab_titles = [dlg.notebook.tab(i, "text") for i in range(dlg.notebook.index("end"))]
            self.assertEqual(
                tab_titles,
                ["Main", "General Settings", "Advanced Settings", "Internal Oligo", "Penalties"],
            )
            dlg.main_tab.left_overhang_var.set("GAATTC")
            dlg.main_tab.right_overhang_var.set("GGATCC")
            cfg = dlg._collect_config()
            self.assertEqual(cfg.left_5prime_overhang, "GAATTC")
            self.assertEqual(cfg.right_5prime_overhang, "GGATCC")
            dlg.destroy()
        finally:
            root.destroy()

    def test_mock_primer3_core_exe_with_five_tab_config(self) -> None:
        rec = SequenceRecord.from_str(
            "HBB_Region",
            "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAG" * 2,
        )
        cfg = Primer3Config(
            targets=[(10, 30)],
            left_5prime_overhang="GAATTC",
            right_5prime_overhang="GGATCC",
        )
        boulder = build_boulder_io(rec, cfg=cfg)
        self.assertIn("SEQUENCE_TARGET=9,21", boulder)

        mock_reply = (
            "PRIMER_LEFT_0=4,20\n"
            "PRIMER_RIGHT_0=110,20\n"
            "PRIMER_LEFT_0_SEQUENCE=TGCATCTGACTCCTGAGGAG\n"
            "PRIMER_RIGHT_0_SEQUENCE=GGTGAGCTGGTTTAGTTACC\n"
            "PRIMER_LEFT_0_TM=60.0\n"
            "PRIMER_RIGHT_0_TM=60.2\n"
            "PRIMER_LEFT_0_GC_PERCENT=55.0\n"
            "PRIMER_RIGHT_0_GC_PERCENT=50.0\n"
            "PRIMER_PAIR_0_PRODUCT_SIZE=107\n=\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            fix = Path(tmp) / "reply.txt"
            fix.write_text(mock_reply, encoding="utf-8")
            exe = Path(tmp) / ("primer3_core.bat" if os.name == "nt" else "primer3_core")
            if os.name == "nt":
                exe.write_text(
                    f'@echo off\npython -c "import sys; sys.stdin.read(); sys.stdout.write(open(r\'{fix}\').read())"\n',
                    encoding="utf-8",
                )
            else:
                exe.write_text(
                    f"#!/usr/bin/env python3\nimport sys\nsys.stdin.read()\nsys.stdout.write(open({str(fix)!r}).read())\n",
                    encoding="utf-8",
                )
                exe.chmod(exe.stat().st_mode | stat.S_IEXEC)

            tool = Primer3Tool()
            res = tool.run(
                ToolJobSpec(
                    tool_id="primer3_core",
                    records=[rec],
                    params={"executable_override": str(exe), "primer3_config": cfg},
                )
            )
            self.assertTrue(res.success)
            self.assertEqual(len(res.added_annotations["HBB_Region"]), 2)
            self.assertIn("GAATTC", res.added_annotations["HBB_Region"][0].notes)


if __name__ == "__main__":
    unittest.main()
