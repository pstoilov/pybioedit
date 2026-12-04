"""Primer3 / Primer3Plus parameter schema, Boulder-IO serializer, and output parser."""

from __future__ import annotations

from dataclasses import dataclass, field
import re
from typing import Any

from ..models import SequenceAnnotation, SequenceRecord


def sanitize_dna_seq(raw: str) -> str:
    """Normalize nucleic acid sequence to uppercase A/C/G/T/N (U -> T, non-ACGT -> N)."""
    cleaned = re.sub(r"[^A-Za-z]", "", raw.upper()).replace("U", "T")
    return "".join(ch if ch in ("A", "C", "G", "T", "N") else "N" for ch in cleaned)


def format_intervals_for_primer3(
    intervals_1based: list[tuple[int, int]],
    seq_len: int,
    first_base_index: int = 0,
) -> str:
    """Convert 1-based inclusive (start, end) intervals to Primer3 'start,len ...' using `first_base_index`."""
    parts: list[str] = []
    shift = int(first_base_index) - 1
    for s1, e1 in intervals_1based:
        s_c = max(1, min(seq_len, int(s1)))
        e_c = max(s_c, min(seq_len, int(e1)))
        parts.append(f"{s_c + shift},{e_c - s_c + 1}")
    return " ".join(parts)


def format_intervals_0based(intervals_1based: list[tuple[int, int]], seq_len: int) -> str:
    """Convert 1-based inclusive (start, end) intervals to Primer3 Boulder 'start0,len ...' string."""
    return format_intervals_for_primer3(intervals_1based, seq_len, first_base_index=0)


def default_primer_name(seq_name: str, set_num: int, role: str) -> str:
    """Build default primer name `<seq8>_P<set_num>_<F|R|Probe>` (sequence name truncated to 8 chars)."""
    prefix = (seq_name.strip() or "Template")[:8]
    role_u = (role or "").strip().upper()
    if role_u in ("F", "FWD", "FORWARD", "LEFT"):
        orient = "F"
    elif role_u in ("R", "REV", "REVERSE", "RIGHT"):
        orient = "R"
    else:
        orient = "Probe"
    return f"{prefix}_P{int(set_num)}_{orient}"


@dataclass
class Primer3Config:
    """Complete Primer3 / Primer3Plus configuration across Main, General, Advanced, Internal, and Penalties."""

    targets: list[tuple[int, int]] = field(default_factory=list)
    excluded_regions: list[tuple[int, int]] = field(default_factory=list)
    included_regions: list[tuple[int, int]] = field(default_factory=list)

    pick_left: bool = True
    left_primer_seq: str = ""
    left_5prime_overhang: str = ""

    pick_right: bool = True
    right_primer_seq: str = ""
    right_5prime_overhang: str = ""

    pick_internal_oligo: bool = False
    internal_oligo_seq: str = ""

    product_size_ranges: str = "100-300 301-600 601-1000"
    primer_opt_size: int = 20
    primer_min_size: int = 18
    primer_max_size: int = 27
    primer_opt_tm: float = 60.0
    primer_min_tm: float = 57.0
    primer_max_tm: float = 63.0
    primer_max_tm_diff: float = 5.0
    primer_min_gc: float = 20.0
    primer_max_gc: float = 80.0
    primer_max_end_stability: float = 9.0
    primer_max_poly_x: int = 5
    primer_gc_clamp: int = 0
    primer_num_return: int = 5

    primer_salt_monovalent: float = 50.0
    primer_salt_divalent: float = 1.5
    primer_dntp_conc: float = 0.6
    primer_dna_conc: float = 50.0
    primer_tm_formula: int = 1
    primer_salt_corrections: int = 1
    primer_thermodynamic_oligo_alignment: int = 1
    primer_thermodynamic_template_alignment: int = 0

    primer_max_ns_accepted: int = 0
    primer_liberal_base: int = 1
    primer_first_base_index: int = 0
    primer_min_left_three_prime_distance: int = 3
    primer_min_right_three_prime_distance: int = 3
    primer_max_self_any: float = 8.0
    primer_max_self_end: float = 3.0
    primer_pair_max_compl_any: float = 8.0
    primer_pair_max_compl_end: float = 3.0
    primer_max_hairpin: float = 47.0
    primer_max_template_mispriming: float = 12.0
    primer_pair_max_template_mispriming: float = 24.0
    primer_lib_ambiguity_codes_consensus: int = 0
    primer_lowercase_masking: int = 0
    primer_pick_anyway: int = 0
    primer_explain_flag: int = 1

    primer_internal_min_size: int = 18
    primer_internal_opt_size: int = 20
    primer_internal_max_size: int = 27
    primer_internal_min_tm: float = 57.0
    primer_internal_opt_tm: float = 60.0
    primer_internal_max_tm: float = 63.0
    primer_internal_min_gc: float = 20.0
    primer_internal_max_gc: float = 80.0
    primer_internal_max_poly_x: int = 5
    primer_internal_max_ns_accepted: int = 0
    primer_internal_max_self_any: float = 12.0
    primer_internal_max_self_end: float = 12.0
    primer_internal_max_hairpin: float = 47.0
    primer_internal_salt_monovalent: float = 50.0
    primer_internal_dna_conc: float = 50.0

    primer_wt_tm_lt: float = 1.0
    primer_wt_tm_gt: float = 1.0
    primer_wt_size_lt: float = 1.0
    primer_wt_size_gt: float = 1.0
    primer_wt_gc_percent_lt: float = 0.0
    primer_wt_gc_percent_gt: float = 0.0
    primer_wt_self_any: float = 0.0
    primer_wt_self_end: float = 0.0
    primer_wt_hairpin: float = 0.0
    primer_wt_num_ns: float = 0.0
    primer_wt_end_stability: float = 0.0
    primer_pair_wt_product_size_lt: float = 0.0
    primer_pair_wt_product_size_gt: float = 0.0
    primer_pair_wt_compl_any: float = 0.0
    primer_pair_wt_compl_end: float = 0.0
    primer_pair_wt_template_mispriming: float = 0.0
    primer_internal_wt_tm_lt: float = 1.0
    primer_internal_wt_tm_gt: float = 1.0
    primer_internal_wt_size_lt: float = 1.0
    primer_internal_wt_size_gt: float = 1.0
    primer_internal_wt_gc_percent_lt: float = 0.0
    primer_internal_wt_gc_percent_gt: float = 0.0
    primer_internal_wt_self_any: float = 0.0
    primer_internal_wt_self_end: float = 0.0
    primer_internal_wt_hairpin: float = 0.0

    def clone(self) -> Primer3Config:
        return Primer3Config(
            targets=list(self.targets),
            excluded_regions=list(self.excluded_regions),
            included_regions=list(self.included_regions),
            pick_left=self.pick_left,
            left_primer_seq=self.left_primer_seq,
            left_5prime_overhang=self.left_5prime_overhang,
            pick_right=self.pick_right,
            right_primer_seq=self.right_primer_seq,
            right_5prime_overhang=self.right_5prime_overhang,
            pick_internal_oligo=self.pick_internal_oligo,
            internal_oligo_seq=self.internal_oligo_seq,
            product_size_ranges=self.product_size_ranges,
            primer_opt_size=self.primer_opt_size,
            primer_min_size=self.primer_min_size,
            primer_max_size=self.primer_max_size,
            primer_opt_tm=self.primer_opt_tm,
            primer_min_tm=self.primer_min_tm,
            primer_max_tm=self.primer_max_tm,
            primer_max_tm_diff=self.primer_max_tm_diff,
            primer_min_gc=self.primer_min_gc,
            primer_max_gc=self.primer_max_gc,
            primer_max_end_stability=self.primer_max_end_stability,
            primer_max_poly_x=self.primer_max_poly_x,
            primer_gc_clamp=self.primer_gc_clamp,
            primer_num_return=self.primer_num_return,
            primer_salt_monovalent=self.primer_salt_monovalent,
            primer_salt_divalent=self.primer_salt_divalent,
            primer_dntp_conc=self.primer_dntp_conc,
            primer_dna_conc=self.primer_dna_conc,
            primer_tm_formula=self.primer_tm_formula,
            primer_salt_corrections=self.primer_salt_corrections,
            primer_thermodynamic_oligo_alignment=self.primer_thermodynamic_oligo_alignment,
            primer_thermodynamic_template_alignment=self.primer_thermodynamic_template_alignment,
            primer_max_ns_accepted=self.primer_max_ns_accepted,
            primer_liberal_base=self.primer_liberal_base,
            primer_first_base_index=self.primer_first_base_index,
            primer_min_left_three_prime_distance=self.primer_min_left_three_prime_distance,
            primer_min_right_three_prime_distance=self.primer_min_right_three_prime_distance,
            primer_max_self_any=self.primer_max_self_any,
            primer_max_self_end=self.primer_max_self_end,
            primer_pair_max_compl_any=self.primer_pair_max_compl_any,
            primer_pair_max_compl_end=self.primer_pair_max_compl_end,
            primer_max_hairpin=self.primer_max_hairpin,
            primer_max_template_mispriming=self.primer_max_template_mispriming,
            primer_pair_max_template_mispriming=self.primer_pair_max_template_mispriming,
            primer_lib_ambiguity_codes_consensus=self.primer_lib_ambiguity_codes_consensus,
            primer_lowercase_masking=self.primer_lowercase_masking,
            primer_pick_anyway=self.primer_pick_anyway,
            primer_explain_flag=self.primer_explain_flag,
            primer_internal_min_size=self.primer_internal_min_size,
            primer_internal_opt_size=self.primer_internal_opt_size,
            primer_internal_max_size=self.primer_internal_max_size,
            primer_internal_min_tm=self.primer_internal_min_tm,
            primer_internal_opt_tm=self.primer_internal_opt_tm,
            primer_internal_max_tm=self.primer_internal_max_tm,
            primer_internal_min_gc=self.primer_internal_min_gc,
            primer_internal_max_gc=self.primer_internal_max_gc,
            primer_internal_max_poly_x=self.primer_internal_max_poly_x,
            primer_internal_max_ns_accepted=self.primer_internal_max_ns_accepted,
            primer_internal_max_self_any=self.primer_internal_max_self_any,
            primer_internal_max_self_end=self.primer_internal_max_self_end,
            primer_internal_max_hairpin=self.primer_internal_max_hairpin,
            primer_internal_salt_monovalent=self.primer_internal_salt_monovalent,
            primer_internal_dna_conc=self.primer_internal_dna_conc,
            primer_wt_tm_lt=self.primer_wt_tm_lt,
            primer_wt_tm_gt=self.primer_wt_tm_gt,
            primer_wt_size_lt=self.primer_wt_size_lt,
            primer_wt_size_gt=self.primer_wt_size_gt,
            primer_wt_gc_percent_lt=self.primer_wt_gc_percent_lt,
            primer_wt_gc_percent_gt=self.primer_wt_gc_percent_gt,
            primer_wt_self_any=self.primer_wt_self_any,
            primer_wt_self_end=self.primer_wt_self_end,
            primer_wt_hairpin=self.primer_wt_hairpin,
            primer_wt_num_ns=self.primer_wt_num_ns,
            primer_wt_end_stability=self.primer_wt_end_stability,
            primer_pair_wt_product_size_lt=self.primer_pair_wt_product_size_lt,
            primer_pair_wt_product_size_gt=self.primer_pair_wt_product_size_gt,
            primer_pair_wt_compl_any=self.primer_pair_wt_compl_any,
            primer_pair_wt_compl_end=self.primer_pair_wt_compl_end,
            primer_pair_wt_template_mispriming=self.primer_pair_wt_template_mispriming,
            primer_internal_wt_tm_lt=self.primer_internal_wt_tm_lt,
            primer_internal_wt_tm_gt=self.primer_internal_wt_tm_gt,
            primer_internal_wt_size_lt=self.primer_internal_wt_size_lt,
            primer_internal_wt_size_gt=self.primer_internal_wt_size_gt,
            primer_internal_wt_gc_percent_lt=self.primer_internal_wt_gc_percent_lt,
            primer_internal_wt_gc_percent_gt=self.primer_internal_wt_gc_percent_gt,
            primer_internal_wt_self_any=self.primer_internal_wt_self_any,
            primer_internal_wt_self_end=self.primer_internal_wt_self_end,
            primer_internal_wt_hairpin=self.primer_internal_wt_hairpin,
        )

    def to_boulder_pairs(self, template: str, seq_id: str = "Template") -> list[tuple[str, str]]:
        seq_len = len(template)
        any_pick = int(self.pick_left or self.pick_right or self.pick_internal_oligo)
        task = "generic" if any_pick else "check_primers"

        pairs: list[tuple[str, str]] = [
            ("SEQUENCE_ID", seq_id),
            ("SEQUENCE_TEMPLATE", template),
            ("PRIMER_TASK", task),
            ("PRIMER_PICK_LEFT_PRIMER", "1" if self.pick_left else "0"),
            ("PRIMER_PICK_RIGHT_PRIMER", "1" if self.pick_right else "0"),
            ("PRIMER_PICK_INTERNAL_OLIGO", "1" if self.pick_internal_oligo else "0"),
        ]

        fbi = int(self.primer_first_base_index)
        if self.targets:
            pairs.append(
                ("SEQUENCE_TARGET", format_intervals_for_primer3(self.targets, seq_len, first_base_index=fbi))
            )
        if self.excluded_regions:
            pairs.append(
                (
                    "SEQUENCE_EXCLUDED_REGION",
                    format_intervals_for_primer3(self.excluded_regions, seq_len, first_base_index=fbi),
                )
            )
        if self.included_regions:
            pairs.append(
                (
                    "SEQUENCE_INCLUDED_REGION",
                    format_intervals_for_primer3(self.included_regions, seq_len, first_base_index=fbi),
                )
            )

        left_seq = sanitize_dna_seq(self.left_primer_seq)
        right_seq = sanitize_dna_seq(self.right_primer_seq)
        oligo_seq = sanitize_dna_seq(self.internal_oligo_seq)
        if left_seq:
            pairs.append(("SEQUENCE_PRIMER", left_seq))
        if right_seq:
            pairs.append(("SEQUENCE_PRIMER_REVCOMP", right_seq))
        if oligo_seq:
            pairs.append(("SEQUENCE_INTERNAL_OLIGO", oligo_seq))

        prod_ranges = self.product_size_ranges.strip() or f"100-{max(150, seq_len)}"
        pairs.extend(
            [
                ("PRIMER_PRODUCT_SIZE_RANGE", prod_ranges),
                ("PRIMER_OPT_SIZE", str(self.primer_opt_size)),
                ("PRIMER_MIN_SIZE", str(self.primer_min_size)),
                ("PRIMER_MAX_SIZE", str(self.primer_max_size)),
                ("PRIMER_OPT_TM", str(self.primer_opt_tm)),
                ("PRIMER_MIN_TM", str(self.primer_min_tm)),
                ("PRIMER_MAX_TM", str(self.primer_max_tm)),
                ("PRIMER_MAX_TM_DIFF", str(self.primer_max_tm_diff)),
                ("PRIMER_MIN_GC", str(self.primer_min_gc)),
                ("PRIMER_MAX_GC", str(self.primer_max_gc)),
                ("PRIMER_MAX_END_STABILITY", str(self.primer_max_end_stability)),
                ("PRIMER_MAX_POLY_X", str(self.primer_max_poly_x)),
                ("PRIMER_GC_CLAMP", str(self.primer_gc_clamp)),
                ("PRIMER_NUM_RETURN", str(self.primer_num_return)),
                ("PRIMER_SALT_MONOVALENT", str(self.primer_salt_monovalent)),
                ("PRIMER_SALT_DIVALENT", str(self.primer_salt_divalent)),
                ("PRIMER_DNTP_CONC", str(self.primer_dntp_conc)),
                ("PRIMER_DNA_CONC", str(self.primer_dna_conc)),
                ("PRIMER_TM_FORMULA", str(self.primer_tm_formula)),
                ("PRIMER_SALT_CORRECTIONS", str(self.primer_salt_corrections)),
                ("PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT", str(self.primer_thermodynamic_oligo_alignment)),
                (
                    "PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT",
                    str(self.primer_thermodynamic_template_alignment),
                ),
                ("PRIMER_MAX_NS_ACCEPTED", str(self.primer_max_ns_accepted)),
                ("PRIMER_LIBERAL_BASE", str(self.primer_liberal_base)),
                ("PRIMER_FIRST_BASE_INDEX", str(self.primer_first_base_index)),
                ("PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE", str(self.primer_min_left_three_prime_distance)),
                (
                    "PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE",
                    str(self.primer_min_right_three_prime_distance),
                ),
                ("PRIMER_MAX_SELF_ANY", str(self.primer_max_self_any)),
                ("PRIMER_MAX_SELF_END", str(self.primer_max_self_end)),
                ("PRIMER_PAIR_MAX_COMPL_ANY", str(self.primer_pair_max_compl_any)),
                ("PRIMER_PAIR_MAX_COMPL_END", str(self.primer_pair_max_compl_end)),
                ("PRIMER_MAX_HAIRPIN", str(self.primer_max_hairpin)),
                ("PRIMER_MAX_TEMPLATE_MISPRIMING", str(self.primer_max_template_mispriming)),
                ("PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING", str(self.primer_pair_max_template_mispriming)),
                (
                    "PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS",
                    str(self.primer_lib_ambiguity_codes_consensus),
                ),
                ("PRIMER_LOWERCASE_MASKING", str(self.primer_lowercase_masking)),
                ("PRIMER_PICK_ANYWAY", str(self.primer_pick_anyway)),
                ("PRIMER_EXPLAIN_FLAG", str(self.primer_explain_flag)),
                ("PRIMER_INTERNAL_MIN_SIZE", str(self.primer_internal_min_size)),
                ("PRIMER_INTERNAL_OPT_SIZE", str(self.primer_internal_opt_size)),
                ("PRIMER_INTERNAL_MAX_SIZE", str(self.primer_internal_max_size)),
                ("PRIMER_INTERNAL_MIN_TM", str(self.primer_internal_min_tm)),
                ("PRIMER_INTERNAL_OPT_TM", str(self.primer_internal_opt_tm)),
                ("PRIMER_INTERNAL_MAX_TM", str(self.primer_internal_max_tm)),
                ("PRIMER_INTERNAL_MIN_GC", str(self.primer_internal_min_gc)),
                ("PRIMER_INTERNAL_MAX_GC", str(self.primer_internal_max_gc)),
                ("PRIMER_INTERNAL_MAX_POLY_X", str(self.primer_internal_max_poly_x)),
                ("PRIMER_INTERNAL_MAX_NS_ACCEPTED", str(self.primer_internal_max_ns_accepted)),
                ("PRIMER_INTERNAL_MAX_SELF_ANY", str(self.primer_internal_max_self_any)),
                ("PRIMER_INTERNAL_MAX_SELF_END", str(self.primer_internal_max_self_end)),
                ("PRIMER_INTERNAL_MAX_HAIRPIN", str(self.primer_internal_max_hairpin)),
                ("PRIMER_INTERNAL_SALT_MONOVALENT", str(self.primer_internal_salt_monovalent)),
                ("PRIMER_INTERNAL_DNA_CONC", str(self.primer_internal_dna_conc)),
                ("PRIMER_WT_TM_LT", str(self.primer_wt_tm_lt)),
                ("PRIMER_WT_TM_GT", str(self.primer_wt_tm_gt)),
                ("PRIMER_WT_SIZE_LT", str(self.primer_wt_size_lt)),
                ("PRIMER_WT_SIZE_GT", str(self.primer_wt_size_gt)),
                ("PRIMER_WT_GC_PERCENT_LT", str(self.primer_wt_gc_percent_lt)),
                ("PRIMER_WT_GC_PERCENT_GT", str(self.primer_wt_gc_percent_gt)),
                ("PRIMER_WT_SELF_ANY", str(self.primer_wt_self_any)),
                ("PRIMER_WT_SELF_END", str(self.primer_wt_self_end)),
                ("PRIMER_WT_HAIRPIN", str(self.primer_wt_hairpin)),
                ("PRIMER_WT_NUM_NS", str(self.primer_wt_num_ns)),
                ("PRIMER_WT_END_STABILITY", str(self.primer_wt_end_stability)),
                ("PRIMER_PAIR_WT_PRODUCT_SIZE_LT", str(self.primer_pair_wt_product_size_lt)),
                ("PRIMER_PAIR_WT_PRODUCT_SIZE_GT", str(self.primer_pair_wt_product_size_gt)),
                ("PRIMER_PAIR_WT_COMPL_ANY", str(self.primer_pair_wt_compl_any)),
                ("PRIMER_PAIR_WT_COMPL_END", str(self.primer_pair_wt_compl_end)),
                (
                    "PRIMER_PAIR_WT_TEMPLATE_MISPRIMING",
                    str(self.primer_pair_wt_template_mispriming),
                ),
                ("PRIMER_INTERNAL_WT_TM_LT", str(self.primer_internal_wt_tm_lt)),
                ("PRIMER_INTERNAL_WT_TM_GT", str(self.primer_internal_wt_tm_gt)),
                ("PRIMER_INTERNAL_WT_SIZE_LT", str(self.primer_internal_wt_size_lt)),
                ("PRIMER_INTERNAL_WT_SIZE_GT", str(self.primer_internal_wt_size_gt)),
                ("PRIMER_INTERNAL_WT_GC_PERCENT_LT", str(self.primer_internal_wt_gc_percent_lt)),
                ("PRIMER_INTERNAL_WT_GC_PERCENT_GT", str(self.primer_internal_wt_gc_percent_gt)),
                ("PRIMER_INTERNAL_WT_SELF_ANY", str(self.primer_internal_wt_self_any)),
                ("PRIMER_INTERNAL_WT_SELF_END", str(self.primer_internal_wt_self_end)),
                ("PRIMER_INTERNAL_WT_HAIRPIN", str(self.primer_internal_wt_hairpin)),
            ]
        )
        return pairs

    def to_boulder_io(self, template: str, seq_id: str = "Template") -> str:
        lines = [f"{k}={v}" for k, v in self.to_boulder_pairs(template, seq_id=seq_id)]
        lines.append("=")
        return "\n".join(lines) + "\n"


def build_boulder_io(record: SequenceRecord, cfg: Primer3Config | None = None) -> str:
    template = sanitize_dna_seq(record.ungapped_sequence_str)
    if len(template) < 36:
        raise ValueError("Template sequence must be at least 36 nt for Primer3 design.")
    active_cfg = cfg if cfg is not None else Primer3Config()
    return active_cfg.to_boulder_io(template, seq_id=record.name)


def parse_boulder_output(boulder_text: str) -> dict[str, str]:
    kv: dict[str, str] = {}
    for raw in boulder_text.splitlines():
        line = raw.strip()
        if not line or line == "=":
            continue
        if "=" in line:
            k, v = line.split("=", 1)
            kv[k.strip()] = v.strip()
    return kv


PRIMER3_RESULT_COLUMNS: list[str] = [
    "Set #",
    "Fwd Span",
    "Forward Sequence (5'->3')",
    "Fwd Tm",
    "Fwd GC",
    "Rev Span",
    "Reverse Sequence (5'->3')",
    "Rev Tm",
    "Rev GC",
    "Probe Span",
    "Probe Sequence (5'->3')",
    "Probe Tm",
    "Probe GC",
    "Product (bp)",
]


def extract_primers_from_primer3_dict(
    res: dict[str, Any],
    seq_name: str,
    num_return: int = 5,
    cfg: Primer3Config | None = None,
) -> tuple[list[SequenceAnnotation], list[tuple]]:
    annotations: list[SequenceAnnotation] = []
    rows: list[tuple] = []
    left_ovh = sanitize_dna_seq(cfg.left_5prime_overhang) if cfg else ""
    right_ovh = sanitize_dna_seq(cfg.right_5prime_overhang) if cfg else ""
    first_base_idx = int(cfg.primer_first_base_index) if cfg is not None else 0
    coord_offset = 1 - first_base_idx

    for pair_idx in range(num_return):
        left_pos_key = f"PRIMER_LEFT_{pair_idx}"
        right_pos_key = f"PRIMER_RIGHT_{pair_idx}"
        int_pos_key = f"PRIMER_INTERNAL_{pair_idx}"
        has_left = left_pos_key in res
        has_right = right_pos_key in res
        has_probe = int_pos_key in res or bool(res.get(f"PRIMER_INTERNAL_{pair_idx}_SEQUENCE"))
        if not has_left and not has_right and not has_probe:
            continue

        pair_num = pair_idx + 1
        set_tag = f"Set#{pair_num}"
        prod_size = int(res.get(f"PRIMER_PAIR_{pair_idx}_PRODUCT_SIZE", 0) or 0)
        l_span_str = l_ordered_seq = l_tm_str = l_gc_str = "-"
        r_span_str = r_ordered_seq = r_tm_str = r_gc_str = "-"
        p_span_str = p_seq_str = p_tm_str = p_gc_str = "-"

        if has_left:
            left_val = res[left_pos_key]
            if isinstance(left_val, str):
                l_start_0, l_len = (int(x) for x in left_val.split(","))
            else:
                l_start_0, l_len = int(left_val[0]), int(left_val[1])
            l_s1 = l_start_0 + coord_offset
            l_e1 = l_s1 + l_len - 1
            l_core = str(res.get(f"PRIMER_LEFT_{pair_idx}_SEQUENCE", "")).strip().upper()
            l_ordered_seq = f"{left_ovh}[{l_core}]" if left_ovh else l_core
            l_full_seq = f"{left_ovh}{l_core}"
            l_tm = float(res.get(f"PRIMER_LEFT_{pair_idx}_TM", 0.0) or 0.0)
            l_gc = float(res.get(f"PRIMER_LEFT_{pair_idx}_GC_PERCENT", 0.0) or 0.0)
            l_span_str = f"{l_s1}..{l_e1}"
            l_tm_str = f"{l_tm:.1f}"
            l_gc_str = f"{l_gc:.1f}%"
            annotations.append(
                SequenceAnnotation(
                    label=default_primer_name(seq_name, pair_num, "F"),
                    name=default_primer_name(seq_name, pair_num, "F"),
                    start=l_s1,
                    end=l_e1,
                    category="Primer site",
                    color="#d84315",
                    strand="+",
                    segments=[(l_s1, l_e1)],
                    notes=f"[{set_tag}] 5'-{l_full_seq}-3' | Tm={l_tm:.1f}C | GC={l_gc:.1f}% | Amplicon={prod_size} bp",
                    tm=l_tm,
                    gc_percent=l_gc,
                    binding_region=(l_s1, l_e1),
                    tail_5prime=left_ovh,
                )
            )

        if has_right:
            right_val = res[right_pos_key]
            if isinstance(right_val, str):
                r_end_0, r_len = (int(x) for x in right_val.split(","))
            else:
                r_end_0, r_len = int(right_val[0]), int(right_val[1])
            r_e1 = r_end_0 + coord_offset
            r_s1 = r_e1 - r_len + 1
            r_core = str(res.get(f"PRIMER_RIGHT_{pair_idx}_SEQUENCE", "")).strip().upper()
            r_ordered_seq = f"{right_ovh}[{r_core}]" if right_ovh else r_core
            r_full_seq = f"{right_ovh}{r_core}"
            r_tm = float(res.get(f"PRIMER_RIGHT_{pair_idx}_TM", 0.0) or 0.0)
            r_gc = float(res.get(f"PRIMER_RIGHT_{pair_idx}_GC_PERCENT", 0.0) or 0.0)
            r_span_str = f"{r_s1}..{r_e1}"
            r_tm_str = f"{r_tm:.1f}"
            r_gc_str = f"{r_gc:.1f}%"
            annotations.append(
                SequenceAnnotation(
                    label=default_primer_name(seq_name, pair_num, "R"),
                    name=default_primer_name(seq_name, pair_num, "R"),
                    start=r_s1,
                    end=r_e1,
                    category="Primer site",
                    color="#6a1b9a",
                    strand="-",
                    segments=[(r_s1, r_e1)],
                    notes=f"[{set_tag}] 5'-{r_full_seq}-3' | Tm={r_tm:.1f}C | GC={r_gc:.1f}% | Amplicon={prod_size} bp",
                    tm=r_tm,
                    gc_percent=r_gc,
                    binding_region=(r_s1, r_e1),
                    tail_5prime=right_ovh,
                )
            )

        if has_probe:
            i_seq = str(res.get(f"PRIMER_INTERNAL_{pair_idx}_SEQUENCE", "")).strip().upper()
            i_tm = float(res.get(f"PRIMER_INTERNAL_{pair_idx}_TM", 0.0) or 0.0)
            i_gc = float(res.get(f"PRIMER_INTERNAL_{pair_idx}_GC_PERCENT", 0.0) or 0.0)
            p_seq_str = i_seq or "-"
            p_tm_str = f"{i_tm:.1f}" if (f"PRIMER_INTERNAL_{pair_idx}_TM" in res) else "-"
            p_gc_str = (
                f"{i_gc:.1f}%"
                if (f"PRIMER_INTERNAL_{pair_idx}_GC_PERCENT" in res)
                else "-"
            )
            if int_pos_key in res:
                int_val = res[int_pos_key]
                if isinstance(int_val, str):
                    i_start_0, i_len = (int(x) for x in int_val.split(","))
                else:
                    i_start_0, i_len = int(int_val[0]), int(int_val[1])
                i_s1 = i_start_0 + coord_offset
                i_e1 = i_s1 + i_len - 1
                p_span_str = f"{i_s1}..{i_e1}"
                annotations.append(
                    SequenceAnnotation(
                        label=default_primer_name(seq_name, pair_num, "Probe"),
                        name=default_primer_name(seq_name, pair_num, "Probe"),
                        start=i_s1,
                        end=i_e1,
                        category="Probe",
                        color="#00838f",
                        strand="+",
                        segments=[(i_s1, i_e1)],
                        notes=f"[{set_tag}] Probe 5'-{i_seq}-3' | Tm={i_tm:.1f}C | GC={i_gc:.1f}%",
                        tm=i_tm,
                        gc_percent=i_gc,
                        binding_region=(i_s1, i_e1),
                    )
                )

        rows.append(
            (
                pair_num,
                l_span_str,
                l_ordered_seq,
                l_tm_str,
                l_gc_str,
                r_span_str,
                r_ordered_seq,
                r_tm_str,
                r_gc_str,
                p_span_str,
                p_seq_str,
                p_tm_str,
                p_gc_str,
                prod_size,
            )
        )

    return annotations, rows


@dataclass
class PrimerOligoStats:
    """Single-oligo thermodynamic and composition statistics from Primer3."""

    role: str  # "Forward", "Reverse", or "Probe"
    span: str = "-"
    length: int = 0
    sequence: str = ""
    tm: float | None = None
    gc_percent: float | None = None
    penalty: float | None = None
    self_any: float | None = None
    self_end: float | None = None
    hairpin: float | None = None
    end_stability: float | None = None
    template_mispriming: float | None = None
    is_thermodynamic: bool = True


@dataclass
class PrimerSetStats:
    """Combined pair (and optional internal probe triple) statistics for one Primer3 set."""

    set_num: int
    left: PrimerOligoStats | None = None
    right: PrimerOligoStats | None = None
    internal: PrimerOligoStats | None = None
    product_size: int = 0
    product_tm: float | None = None
    pair_penalty: float | None = None
    triple_penalty: float | None = None
    tm_diff: float | None = None
    probe_tm_delta: float | None = None
    compl_any: float | None = None
    compl_end: float | None = None
    template_mispriming: float | None = None
    is_thermodynamic: bool = True


@dataclass
class Primer3DesignStats:
    """Complete per-set statistics and Primer3 filtering explanations for a design run."""

    sets: list[PrimerSetStats] = field(default_factory=list)
    left_explain: str = ""
    right_explain: str = ""
    internal_explain: str = ""
    pair_explain: str = ""
    is_thermodynamic: bool = True


def _opt_float(res: dict[str, Any], *keys: str) -> float | None:
    for k in keys:
        if k in res and res[k] not in (None, ""):
            try:
                return float(res[k])
            except (TypeError, ValueError):
                pass
    return None


def _parse_pos_len(val: Any) -> tuple[int, int] | None:
    if val is None:
        return None
    if isinstance(val, str):
        parts = [x.strip() for x in val.split(",")]
        if len(parts) >= 2:
            return int(parts[0]), int(parts[1])
        return None
    try:
        return int(val[0]), int(val[1])
    except (TypeError, ValueError, IndexError):
        return None


def extract_primer3_stats(
    res: dict[str, Any],
    num_return: int = 5,
    cfg: Primer3Config | None = None,
) -> Primer3DesignStats:
    """Extract single-oligo and pair/triple combination statistics from a Primer3 output dict."""
    is_th = bool(cfg.primer_thermodynamic_oligo_alignment) if cfg is not None else any(
        k.endswith("_TH") for k in res
    )
    left_ovh = sanitize_dna_seq(cfg.left_5prime_overhang) if cfg else ""
    right_ovh = sanitize_dna_seq(cfg.right_5prime_overhang) if cfg else ""
    first_base_idx = int(cfg.primer_first_base_index) if cfg is not None else 0
    coord_offset = 1 - first_base_idx

    sets: list[PrimerSetStats] = []
    for pair_idx in range(num_return):
        left_pos_key = f"PRIMER_LEFT_{pair_idx}"
        right_pos_key = f"PRIMER_RIGHT_{pair_idx}"
        int_pos_key = f"PRIMER_INTERNAL_{pair_idx}"
        has_left = left_pos_key in res or bool(res.get(f"PRIMER_LEFT_{pair_idx}_SEQUENCE"))
        has_right = right_pos_key in res or bool(res.get(f"PRIMER_RIGHT_{pair_idx}_SEQUENCE"))
        has_probe = int_pos_key in res or bool(res.get(f"PRIMER_INTERNAL_{pair_idx}_SEQUENCE"))
        if not has_left and not has_right and not has_probe:
            continue

        def _extract_oligo(prefix: str, role: str, is_right: bool = False, ovh: str = "") -> PrimerOligoStats:
            pos_val = _parse_pos_len(res.get(prefix))
            span = "-"
            length = 0
            if pos_val is not None:
                p0, ln = pos_val
                length = ln
                if is_right:
                    e1 = p0 + coord_offset
                    s1 = e1 - ln + 1
                else:
                    s1 = p0 + coord_offset
                    e1 = s1 + ln - 1
                span = f"{s1}..{e1}"
            core = str(res.get(f"{prefix}_SEQUENCE", "")).strip().upper()
            if length == 0 and core:
                length = len(core)
            seq_disp = f"{ovh}[{core}]" if (ovh and core) else core
            return PrimerOligoStats(
                role=role,
                span=span,
                length=length,
                sequence=seq_disp,
                tm=_opt_float(res, f"{prefix}_TM"),
                gc_percent=_opt_float(res, f"{prefix}_GC_PERCENT"),
                penalty=_opt_float(res, f"{prefix}_PENALTY"),
                self_any=_opt_float(res, f"{prefix}_SELF_ANY_TH", f"{prefix}_SELF_ANY"),
                self_end=_opt_float(res, f"{prefix}_SELF_END_TH", f"{prefix}_SELF_END"),
                hairpin=_opt_float(res, f"{prefix}_HAIRPIN_TH", f"{prefix}_HAIRPIN"),
                end_stability=_opt_float(res, f"{prefix}_END_STABILITY"),
                template_mispriming=_opt_float(
                    res,
                    f"{prefix}_TEMPLATE_MISPRIMING_TH",
                    f"{prefix}_TEMPLATE_MISPRIMING",
                ),
                is_thermodynamic=is_th,
            )

        left_st = _extract_oligo(left_pos_key, "Forward", is_right=False, ovh=left_ovh) if has_left else None
        right_st = _extract_oligo(right_pos_key, "Reverse", is_right=True, ovh=right_ovh) if has_right else None
        int_st = _extract_oligo(int_pos_key, "Probe", is_right=False, ovh="") if has_probe else None

        pair_prefix = f"PRIMER_PAIR_{pair_idx}"
        prod_size = int(res.get(f"{pair_prefix}_PRODUCT_SIZE", 0) or 0)
        prod_tm = _opt_float(res, f"{pair_prefix}_PRODUCT_TM")
        pair_pen = _opt_float(res, f"{pair_prefix}_PENALTY")
        compl_any = _opt_float(res, f"{pair_prefix}_COMPL_ANY_TH", f"{pair_prefix}_COMPL_ANY")
        compl_end = _opt_float(res, f"{pair_prefix}_COMPL_END_TH", f"{pair_prefix}_COMPL_END")
        pair_misp = _opt_float(
            res,
            f"{pair_prefix}_TEMPLATE_MISPRIMING_TH",
            f"{pair_prefix}_TEMPLATE_MISPRIMING",
        )

        tm_diff: float | None = None
        if left_st is not None and right_st is not None and left_st.tm is not None and right_st.tm is not None:
            tm_diff = abs(left_st.tm - right_st.tm)

        probe_tm_delta: float | None = None
        if int_st is not None and int_st.tm is not None:
            primer_tms = [o.tm for o in (left_st, right_st) if o is not None and o.tm is not None]
            if primer_tms:
                probe_tm_delta = int_st.tm - (sum(primer_tms) / len(primer_tms))

        triple_pen: float | None = None
        if int_st is not None and pair_pen is not None and int_st.penalty is not None:
            triple_pen = pair_pen + int_st.penalty

        sets.append(
            PrimerSetStats(
                set_num=pair_idx + 1,
                left=left_st,
                right=right_st,
                internal=int_st,
                product_size=prod_size,
                product_tm=prod_tm,
                pair_penalty=pair_pen,
                triple_penalty=triple_pen,
                tm_diff=tm_diff,
                probe_tm_delta=probe_tm_delta,
                compl_any=compl_any,
                compl_end=compl_end,
                template_mispriming=pair_misp,
                is_thermodynamic=is_th,
            )
        )

    return Primer3DesignStats(
        sets=sets,
        left_explain=str(res.get("PRIMER_LEFT_EXPLAIN", "") or "").strip(),
        right_explain=str(res.get("PRIMER_RIGHT_EXPLAIN", "") or "").strip(),
        internal_explain=str(res.get("PRIMER_INTERNAL_EXPLAIN", "") or "").strip(),
        pair_explain=str(res.get("PRIMER_PAIR_EXPLAIN", "") or "").strip(),
        is_thermodynamic=is_th,
    )
