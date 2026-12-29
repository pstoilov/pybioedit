"""End-to-end tests for Primer3 five-tab configuration + Boulder-IO execution."""

from __future__ import annotations

import os
from pathlib import Path
import stat
import tempfile
import unittest

from pybioedit.models import SequenceRecord
from pybioedit.tools import Primer3Config, Primer3Tool, ToolJobSpec, build_boulder_io


class TestPrimer3FiveTabDialogAndExecution(unittest.TestCase):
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

    def test_primer3_py_target_flanks_region_and_multi_excluded_works(self) -> None:
        from pybioedit.tools.primer3_tool import HAS_PRIMER3_PY

        if not HAS_PRIMER3_PY:
            self.skipTest("primer3-py not installed")

        # Realistic genomic-like template (pUC18 snippet) with target 140..360 -> primers must flank it
        from pybioedit.io.registry import read_sequence_file

        puc = read_sequence_file(Path(__file__).resolve().parents[1] / "examples" / "pUC18.gb")[0]
        tpl = SequenceRecord.from_str("Slice", puc.ungapped_sequence_str[:600])

        cfg = Primer3Config(
            targets=[(140, 360)],
            excluded_regions=[(150, 200), (260, 310)],
            product_size_ranges="250-580",
            primer_num_return=2,
        )
        tool = Primer3Tool()
        res = tool.run(ToolJobSpec(tool_id="primer3_core", records=[tpl], params={"primer3_config": cfg}))
        self.assertTrue(res.success)
        anns = res.added_annotations.get("Slice", [])
        self.assertGreaterEqual(len(anns), 2)
        left_ann = next(a for a in anns if a.strand == "+")
        right_ann = next(a for a in anns if a.strand == "-")
        # Forward primer must end before target start (140); reverse primer must start after target end (360)
        self.assertLess(left_ann.end, 140)
        self.assertGreater(right_ann.start, 360)


if __name__ == "__main__":
    unittest.main()
