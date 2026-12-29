"""Primer3 PCR primer & hybridization probe design wrapper (primer3-py or primer3_core CLI)."""

from __future__ import annotations

import importlib.util
import threading
from typing import Any

from ..models import SequenceRecord
from .base import (
    BaseLocalTool,
    ProgressCallback,
    ToolJobResult,
    ToolJobSpec,
    run_cancellable_subprocess,
)
from .primer3_config import (
    PRIMER3_RESULT_COLUMNS,
    Primer3Config,
    build_boulder_io,
    extract_primer3_stats,
    extract_primers_from_primer3_dict,
    parse_boulder_output,
    sanitize_dna_seq,
)

def _has_primer3_bindings() -> bool:
    """Return True only when the `primer3.bindings` submodule is actually importable.

    Checking `primer3` alone can false-positive in PyInstaller bundles when only data
    files (`--collect-data primer3`) were collected without compiled submodules.
    """
    try:
        return importlib.util.find_spec("primer3.bindings") is not None
    except (ImportError, ValueError):
        return False


HAS_PRIMER3_PY: bool = _has_primer3_bindings()


def config_from_params(params: dict[str, Any], template_len: int) -> Primer3Config:
    """Build a Primer3Config from a ToolJobSpec.params dictionary (including legacy keys)."""
    if isinstance(params.get("primer3_config"), Primer3Config):
        return params["primer3_config"].clone()

    cfg = Primer3Config(product_size_ranges=f"100-{max(150, template_len)}")
    if "target_start" in params and "target_end" in params:
        cfg.targets = [(int(params["target_start"]), int(params["target_end"]))]
    for key in (
        "targets",
        "excluded_regions",
        "included_regions",
        "pick_left",
        "left_primer_seq",
        "left_5prime_overhang",
        "pick_right",
        "right_primer_seq",
        "right_5prime_overhang",
        "pick_internal_oligo",
        "internal_oligo_seq",
        "product_size_ranges",
        "primer_opt_size",
        "primer_min_size",
        "primer_max_size",
        "primer_opt_tm",
        "primer_min_tm",
        "primer_max_tm",
        "primer_max_tm_diff",
        "primer_min_gc",
        "primer_max_gc",
        "primer_max_end_stability",
        "primer_max_poly_x",
        "primer_gc_clamp",
        "primer_num_return",
        "primer_salt_monovalent",
        "primer_salt_divalent",
        "primer_dntp_conc",
        "primer_dna_conc",
        "primer_tm_formula",
        "primer_salt_corrections",
        "primer_thermodynamic_oligo_alignment",
        "primer_thermodynamic_template_alignment",
        "primer_max_ns_accepted",
        "primer_liberal_base",
        "primer_first_base_index",
        "primer_min_left_three_prime_distance",
        "primer_min_right_three_prime_distance",
        "primer_max_self_any",
        "primer_max_self_end",
        "primer_pair_max_compl_any",
        "primer_pair_max_compl_end",
        "primer_max_hairpin",
        "primer_max_template_mispriming",
        "primer_pair_max_template_mispriming",
        "primer_lib_ambiguity_codes_consensus",
        "primer_lowercase_masking",
        "primer_pick_anyway",
        "primer_explain_flag",
        "primer_internal_min_size",
        "primer_internal_opt_size",
        "primer_internal_max_size",
        "primer_internal_min_tm",
        "primer_internal_opt_tm",
        "primer_internal_max_tm",
        "primer_internal_min_gc",
        "primer_internal_max_gc",
        "primer_internal_max_poly_x",
        "primer_internal_max_ns_accepted",
        "primer_internal_max_self_any",
        "primer_internal_max_self_end",
        "primer_internal_max_hairpin",
        "primer_internal_salt_monovalent",
        "primer_internal_dna_conc",
        "primer_wt_tm_lt",
        "primer_wt_tm_gt",
        "primer_wt_size_lt",
        "primer_wt_size_gt",
        "primer_wt_gc_percent_lt",
        "primer_wt_gc_percent_gt",
        "primer_wt_self_any",
        "primer_wt_self_end",
        "primer_wt_hairpin",
        "primer_wt_num_ns",
        "primer_wt_end_stability",
        "primer_pair_wt_product_size_lt",
        "primer_pair_wt_product_size_gt",
        "primer_pair_wt_compl_any",
        "primer_pair_wt_compl_end",
        "primer_pair_wt_template_mispriming",
        "primer_internal_wt_tm_lt",
        "primer_internal_wt_tm_gt",
        "primer_internal_wt_size_lt",
        "primer_internal_wt_size_gt",
        "primer_internal_wt_gc_percent_lt",
        "primer_internal_wt_gc_percent_gt",
        "primer_internal_wt_self_any",
        "primer_internal_wt_self_end",
        "primer_internal_wt_hairpin",
    ):
        if key in params and params[key] is not None:
            setattr(cfg, key, params[key])

    if "opt_tm" in params:
        cfg.primer_opt_tm = float(params["opt_tm"])
    if "min_tm" in params:
        cfg.primer_min_tm = float(params["min_tm"])
    if "max_tm" in params:
        cfg.primer_max_tm = float(params["max_tm"])
    if "opt_size" in params:
        cfg.primer_opt_size = int(params["opt_size"])
    if "min_size" in params:
        cfg.primer_min_size = int(params["min_size"])
    if "max_size" in params:
        cfg.primer_max_size = int(params["max_size"])
    if "num_return" in params:
        cfg.primer_num_return = int(params["num_return"])
    if "product_min" in params and "product_max" in params:
        cfg.product_size_ranges = f"{int(params['product_min'])}-{int(params['product_max'])}"

    return cfg


class Primer3Tool(BaseLocalTool):
    """Designs PCR primers & probes via primer3-py or primer3_core Boulder-IO CLI."""

    tool_id = "primer3_core"
    display_name = "Primer3"
    binary_names = ("primer3_core", "primer3_core.exe", "primer3", "primer3.exe")

    def run(
        self,
        spec: ToolJobSpec,
        prefs=None,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        if HAS_PRIMER3_PY and not spec.params.get("executable_override"):
            return self._run_via_python_bindings(spec, progress_cb=progress_cb)
        return super().run(
            spec=spec, prefs=prefs, cancel_event=cancel_event, progress_cb=progress_cb
        )

    def _run_via_python_bindings(
        self, spec: ToolJobSpec, progress_cb: ProgressCallback | None = None
    ) -> ToolJobResult:
        import primer3.bindings as primer3_bindings

        if not spec.records:
            raise ValueError("No sequence selected for Primer3.")
        idx = max(0, min(len(spec.records) - 1, spec.target_record_index))
        rec = spec.records[idx]
        template = sanitize_dna_seq(rec.ungapped_sequence_str)
        if len(template) < 36:
            raise ValueError("Template sequence must be at least 36 nt for Primer3 design.")

        cfg = config_from_params(spec.params, len(template))
        if progress_cb is not None:
            progress_cb(f"Designing primers for {rec.name} via primer3-py...")

        pairs = cfg.to_boulder_pairs(template, seq_id=rec.name)
        seq_args: dict[str, Any] = {}
        global_args: dict[str, Any] = {}
        for k, v in pairs:
            if k.startswith("SEQUENCE_"):
                if k in ("SEQUENCE_TARGET", "SEQUENCE_EXCLUDED_REGION") and isinstance(v, str):
                    intervals = [
                        [int(p) for p in tok.split(",")]
                        for tok in v.split()
                        if "," in tok
                    ]
                    seq_args[k] = intervals
                elif k == "SEQUENCE_INCLUDED_REGION" and isinstance(v, str):
                    toks = [tok for tok in v.split() if "," in tok]
                    if toks:
                        seq_args[k] = [int(p) for p in toks[0].split(",")]
                else:
                    seq_args[k] = v
            elif k.startswith("PRIMER_"):
                global_args[k] = v

        raw_res = primer3_bindings.design_primers(seq_args, global_args)
        anns, rows = extract_primers_from_primer3_dict(
            raw_res, rec.name, num_return=cfg.primer_num_return, cfg=cfg
        )
        p3_stats = extract_primer3_stats(
            raw_res, num_return=cfg.primer_num_return, cfg=cfg
        )
        summary_msg = (
            f"Designed {len(rows)} primer/probe set(s) for {rec.name}."
            if rows
            else f"No primer pairs met the current constraints for {rec.name} — see Primer3 Explain below."
        )
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=summary_msg,
            added_annotations={rec.name: anns} if anns else {},
            columns=list(PRIMER3_RESULT_COLUMNS),
            tabular_rows=rows,
            metadata={"primer3_stats": p3_stats},
        )

    def execute_in_workdir(
        self,
        spec: ToolJobSpec,
        executable: str,
        workdir,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        if not spec.records:
            raise ValueError("No sequence selected for Primer3.")
        idx = max(0, min(len(spec.records) - 1, spec.target_record_index))
        rec = spec.records[idx]
        template = sanitize_dna_seq(rec.ungapped_sequence_str)
        if len(template) < 36:
            raise ValueError("Template sequence must be at least 36 nt for Primer3 design.")

        cfg = config_from_params(spec.params, len(template))
        boulder_in = build_boulder_io(rec, cfg=cfg)
        in_file = workdir / "primer3_input.txt"
        in_file.write_text(boulder_in, encoding="utf-8")

        rc, out, err = run_cancellable_subprocess(
            [executable],
            cwd=str(workdir),
            stdin_text=boulder_in,
            cancel_event=cancel_event,
            timeout_sec=120.0,
        )
        if rc != 0:
            detail = (err or out or "").strip()
            raise RuntimeError(f"primer3_core failed (exit code {rc}).\n{detail}".strip())

        parsed = parse_boulder_output(out)
        if "PRIMER_ERROR" in parsed:
            raise RuntimeError(f"Primer3 error: {parsed['PRIMER_ERROR']}")

        anns, rows = extract_primers_from_primer3_dict(
            parsed, rec.name, num_return=cfg.primer_num_return, cfg=cfg
        )
        p3_stats = extract_primer3_stats(
            parsed, num_return=cfg.primer_num_return, cfg=cfg
        )
        summary_msg = (
            f"Designed {len(rows)} primer/probe set(s) for {rec.name}."
            if rows
            else f"No primer pairs met the current constraints for {rec.name} — see Primer3 Explain below."
        )
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=summary_msg,
            added_annotations={rec.name: anns} if anns else {},
            columns=list(PRIMER3_RESULT_COLUMNS),
            tabular_rows=rows,
            raw_stdout=out,
            raw_stderr=err,
            metadata={"primer3_stats": p3_stats},
        )
