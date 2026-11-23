"""pLannotate automated plasmid feature annotation wrapper."""

from __future__ import annotations

import os
from pathlib import Path
import threading

from ..io.alignment_io import format_fasta, parse_genbank
from ..models import SequenceRecord
from .base import (
    BaseLocalTool,
    ProgressCallback,
    ToolJobResult,
    ToolJobSpec,
    run_cancellable_subprocess,
)


class PlannotateTool(BaseLocalTool):
    """Runs pLannotate CLI on a plasmid sequence and imports detected features as annotations."""

    tool_id = "plannotate"
    display_name = "pLannotate"
    binary_names = ("plannotate", "plannotate.exe", "plannotate.bat")

    def execute_in_workdir(
        self,
        spec: ToolJobSpec,
        executable: str,
        workdir: Path,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        if not spec.records:
            raise ValueError("No sequence selected for pLannotate.")
        idx = max(0, min(len(spec.records) - 1, spec.target_record_index))
        rec = spec.records[idx]
        if rec.is_toggled_protein or rec.ungapped_length == 0:
            raise ValueError("pLannotate requires a non-empty nucleic acid sequence.")

        in_fa = workdir / f"{rec.name}.fasta"
        out_dir = workdir / "plannotate_out"
        out_dir.mkdir(parents=True, exist_ok=True)
        in_fa.write_text(
            format_fasta([SequenceRecord.from_str(rec.name, rec.ungapped_sequence_str)]),
            encoding="utf-8",
        )

        cmd = [
            executable,
            "batch",
            "-i",
            str(in_fa),
            "-o",
            str(out_dir),
            "-f",
            rec.name,
        ]
        if not rec.is_circular and not spec.params.get("force_circular", False):
            cmd.append("--linear")

        exe_dir = os.path.dirname(str(Path(executable).resolve())) or None
        if progress_cb is not None:
            progress_cb(f"Annotating '{rec.name}' with pLannotate...")

        rc, out, err = run_cancellable_subprocess(cmd, cwd=exe_dir, cancel_event=cancel_event)
        if rc != 0:
            detail = (err or out or "").strip()
            raise RuntimeError(f"pLannotate failed (exit code {rc}).\n{detail}".strip())

        gb_candidates = sorted(out_dir.glob("*.gbk")) + sorted(out_dir.glob("*.gb"))
        if not gb_candidates:
            raise RuntimeError("pLannotate completed without producing a GenBank (.gbk/.gb) file.")

        annotated_recs = parse_genbank(gb_candidates[0].read_text(encoding="utf-8", errors="replace"))
        if not annotated_recs:
            raise RuntimeError("Could not parse annotated features from pLannotate GenBank output.")

        anns = annotated_recs[0].annotations
        rows = [
            (
                ann.name or ann.label,
                ann.category,
                f"{ann.start}..{ann.end}",
                ann.strand or ".",
                ann.notes[:80],
            )
            for ann in anns
        ]
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=f"pLannotate detected {len(anns)} feature(s) on {rec.name}.",
            added_annotations={rec.name: anns},
            columns=["Feature", "Category", "Span", "Strand", "Notes"],
            tabular_rows=rows,
            raw_stdout=out,
            raw_stderr=err,
        )
