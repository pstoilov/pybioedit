"""Multiple-sequence alignment CLI tool plugins (MUSCLE v5 bundled, MAFFT optional)."""

from __future__ import annotations

from dataclasses import dataclass
import os
from pathlib import Path
import tempfile
import threading
from typing import Literal

from ..io.alignment_io import format_fasta, parse_sequences
from ..models import SequenceRecord
from .base import BaseLocalTool, ProgressCallback, ToolJobResult, ToolJobSpec, run_cancellable_subprocess
from .registry import find_tool_executable, get_external_bin_dir


@dataclass
class MuscleOptions:
    """Parameters for MUSCLE v5 multiple sequence alignment."""

    algorithm: Literal["align", "super5"] = "align"
    threads: int = 0          # 0 = let MUSCLE auto-detect CPU cores
    perturb: int = 0          # Random perturbation seed (0 = default deterministic)
    perm: Literal["none", "abc", "acb", "bca"] = "none"
    consiters: int = 2        # Consistency iterations (PPP / -align)
    refineiters: int = 100    # Refinement iterations (PPP / -align)

    def build_v5_args(self, exe_path: str, in_fa: str, out_fa: str) -> list[str]:
        mode_flag = "-super5" if self.algorithm == "super5" else "-align"
        cmd = [exe_path, mode_flag, in_fa, "-output", out_fa]
        if int(self.threads) > 0:
            cmd.extend(["-threads", str(int(self.threads))])
        if int(self.perturb) > 0:
            cmd.extend(["-perturb", str(int(self.perturb))])
        if self.perm in ("abc", "acb", "bca"):
            cmd.extend(["-perm", self.perm])
        if self.algorithm == "align":
            if int(self.consiters) != 2:
                cmd.extend(["-consiters", str(max(0, int(self.consiters)))])
            if int(self.refineiters) != 100:
                cmd.extend(["-refineiters", str(max(0, int(self.refineiters)))])
        return cmd


@dataclass
class MafftOptions:
    """Parameters for optional user-installed MAFFT alignment."""

    strategy: Literal["auto", "linsi", "fftns2"] = "auto"
    threads: int = 0  # 0 = auto (-1 in MAFFT)

    def build_args(self, exe_path: str, in_fa: str) -> list[str]:
        cmd = [exe_path]
        if self.strategy == "linsi":
            cmd.extend(["--localpair", "--maxiterate", "1000"])
        elif self.strategy == "fftns2":
            cmd.extend(["--retree", "2", "--maxiterate", "0"])
        else:
            cmd.append("--auto")
        if int(self.threads) > 0:
            cmd.extend(["--thread", str(int(self.threads))])
        cmd.append(in_fa)
        return cmd


def find_aligner_executable(tool_name: str, configured_path: str = "") -> str | None:
    return find_tool_executable(tool_name, configured_path=configured_path)


def run_cli_aligner(
    records: list[SequenceRecord],
    executable: str,
    cancel_event: threading.Event | None = None,
    muscle_options: MuscleOptions | None = None,
    mafft_options: MafftOptions | None = None,
) -> list[SequenceRecord]:
    ungapped = [
        SequenceRecord.from_str(
            r.name,
            r.sequence_str.replace("-", "").replace(".", ""),
            r.description,
            r.locked,
        )
        for r in records
    ]
    empty_seqs = [r.name for r in ungapped if len(r.seq) == 0]
    if empty_seqs:
        raise ValueError(f"Cannot align empty sequence(s): {', '.join(empty_seqs)}")

    exe_path = str(Path(executable).resolve())
    exe_dir = os.path.dirname(exe_path) or None
    exe_name = os.path.basename(exe_path).lower()

    with tempfile.TemporaryDirectory() as tmp:
        in_fa = os.path.join(tmp, "input.fasta")
        out_fa = os.path.join(tmp, "aligned.fasta")
        with open(in_fa, "w", encoding="utf-8") as fh:
            fh.write(format_fasta(ungapped))

        if "mafft" in exe_name:
            m_opts = mafft_options or MafftOptions()
            rc, out, err = run_cancellable_subprocess(
                m_opts.build_args(exe_path, in_fa), cwd=exe_dir, cancel_event=cancel_event
            )
            if rc != 0:
                detail = (err or out or "").strip()
                raise RuntimeError(f"MAFFT failed (exit code {rc}).\n{detail}".strip())
            aligned_text = out
        elif "muscle" in exe_name:
            mu_opts = muscle_options or MuscleOptions()
            v5_cmd = mu_opts.build_v5_args(exe_path, in_fa, out_fa)
            rc, out, err = run_cancellable_subprocess(
                v5_cmd,
                cwd=exe_dir,
                cancel_event=cancel_event,
            )
            if rc != 0:
                # Fallback for legacy MUSCLE v3 (-in / -out)
                rc2, out2, err2 = run_cancellable_subprocess(
                    [exe_path, "-in", in_fa, "-out", out_fa],
                    cwd=exe_dir,
                    cancel_event=cancel_event,
                )
                if rc2 != 0:
                    detail = (err or err2 or out or out2 or "").strip()
                    raise RuntimeError(f"MUSCLE failed (exit code {rc2}).\n{detail}".strip())
            with open(out_fa, encoding="utf-8") as fh:
                aligned_text = fh.read()
        else:
            rc, out, err = run_cancellable_subprocess(
                [exe_path, "-i", in_fa, "-o", out_fa, "--force"],
                cwd=exe_dir,
                cancel_event=cancel_event,
            )
            if rc != 0:
                detail = (err or out or "").strip()
                raise RuntimeError(f"External aligner failed (exit code {rc}).\n{detail}".strip())
            with open(out_fa, encoding="utf-8") as fh:
                aligned_text = fh.read()

    aligned_recs = parse_sequences(aligned_text)
    if not aligned_recs:
        raise RuntimeError("External aligner produced empty output.")

    meta_map = {
        r.name: (r.locked, r.description, r.notes, [a.clone() for a in r.annotations], r.is_toggled_protein)
        for r in records
    }
    for rec in aligned_recs:
        if rec.name in meta_map:
            locked, desc, notes, anns, is_prot = meta_map[rec.name]
            rec.locked = locked
            if not rec.description:
                rec.description = desc
            rec.notes = notes
            rec.annotations = anns
            rec.is_toggled_protein = is_prot
    return aligned_recs


class MultipleAlignerTool(BaseLocalTool):
    def __init__(self, tool_id: str, display_name: str, binary_names: tuple[str, ...]):
        self.tool_id = tool_id
        self.display_name = display_name
        self.binary_names = binary_names

    def execute_in_workdir(
        self,
        spec: ToolJobSpec,
        executable: str,
        workdir: Path,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        if len(spec.records) < 2:
            raise ValueError("At least two sequences are required for alignment.")
        mu_opts = spec.params.get("muscle_options") if spec.params else None
        ma_opts = spec.params.get("mafft_options") if spec.params else None
        aligned = run_cli_aligner(
            spec.records,
            executable,
            cancel_event=cancel_event,
            muscle_options=mu_opts if isinstance(mu_opts, MuscleOptions) else None,
            mafft_options=ma_opts if isinstance(ma_opts, MafftOptions) else None,
        )
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=f"Aligned {len(aligned)} sequences via {self.display_name}.",
            new_records=aligned,
        )


__all__ = [
    "MafftOptions",
    "MultipleAlignerTool",
    "MuscleOptions",
    "find_aligner_executable",
    "get_external_bin_dir",
    "run_cli_aligner",
]
