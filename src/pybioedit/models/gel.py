"""Reusable, toolkit-agnostic gel electrophoresis simulation models and ladder registry.

Designed with zero GUI dependencies so it can be shared across Restriction Digest,
Compare Sequences by Digest, PCR fragment visualization, Southern/Northern blots,
and future protein SDS-PAGE electrophoresis.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import json
import math
from pathlib import Path
from typing import Any, Literal

from ..constants import COMPLEMENT_MAP

GelMatrixType = Literal["agarose_dna", "page_dna", "agarose_rna", "sds_page_protein"]
DetectionMethod = Literal["stain", "end_label", "southern_blot"]

DETECTION_METHOD_LABELS: dict[DetectionMethod, str] = {
    "stain": "Stain (Mass-Proportional)",
    "end_label": "End Label on Fragments (Equal Molar)",
    "southern_blot": "Southern Blot (Probe Hybridization)",
}


@dataclass
class GelBand:
    """Single band rendered in a simulated electrophoresis gel lane."""

    size: float
    intensity: float = 1.0  # Normalized to [0.0, 1.0] within its lane
    label: str = ""
    tooltip: str = ""
    is_reference: bool = False
    meta: dict[str, Any] = field(default_factory=dict)


@dataclass
class GelLane:
    """Single lane on a simulated electrophoresis gel."""

    name: str
    bands: list[GelBand] = field(default_factory=list)
    is_ladder: bool = False
    group_label: str = ""
    note: str = ""
    meta: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class GelLadder:
    """Molecular weight / size standard ladder definition."""

    name: str
    sizes: tuple[int, ...]
    reference_sizes: tuple[int, ...] = ()
    unit: str = "bp"
    matrix_type: GelMatrixType = "agarose_dna"
    builtin: bool = True


@dataclass
class GelSimulationConfig:
    """Visual and physical parameters governing gel electrophoresis simulation."""

    concentration_pct: float = 1.0
    matrix_type: GelMatrixType = "agarose_dna"
    detection_method: DetectionMethod = "stain"
    dark_uv_style: bool = True
    show_band_labels: bool = True
    ladder_name: str = "NEB 1 kb Plus"


BUILTIN_LADDERS: dict[str, GelLadder] = {
    "NEB 1 kb Plus": GelLadder(
        name="NEB 1 kb Plus",
        sizes=(
            10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1200,
            1000, 900, 800, 700, 600, 500, 400, 300, 200, 100,
        ),
        reference_sizes=(3000, 1000, 500),
        unit="bp",
        matrix_type="agarose_dna",
        builtin=True,
    ),
    "NEB 1 kb": GelLadder(
        name="NEB 1 kb",
        sizes=(10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500),
        reference_sizes=(3000,),
        unit="bp",
        matrix_type="agarose_dna",
        builtin=True,
    ),
    "NEB 100 bp": GelLadder(
        name="NEB 100 bp",
        sizes=(1517, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100),
        reference_sizes=(1000, 500),
        unit="bp",
        matrix_type="agarose_dna",
        builtin=True,
    ),
    "GeneRuler 1 kb Plus": GelLadder(
        name="GeneRuler 1 kb Plus",
        sizes=(
            20000, 10000, 7000, 5000, 4000, 3000, 2000, 1500,
            1000, 700, 500, 400, 300, 200, 75,
        ),
        reference_sizes=(5000, 1500, 500),
        unit="bp",
        matrix_type="agarose_dna",
        builtin=True,
    ),
    "Lambda HindIII": GelLadder(
        name="Lambda HindIII",
        sizes=(23130, 9416, 6557, 4361, 2322, 2027, 564, 125),
        reference_sizes=(23130, 2322),
        unit="bp",
        matrix_type="agarose_dna",
        builtin=True,
    ),
}


def format_size_label(size: float, unit: str = "bp") -> str:
    """Format a fragment size cleanly (e.g., 3000 bp -> '3.0 kb', 750 bp -> '750 bp')."""
    val = float(size)
    if unit == "bp" and val >= 1000.0:
        kb = val / 1000.0
        if abs(kb - round(kb)) < 0.05:
            return f"{int(round(kb))} kb"
        return f"{kb:.1f} kb"
    if abs(val - round(val)) < 1e-6:
        return f"{int(round(val))} {unit}"
    return f"{val:.1f} {unit}"


def gel_resolution_limits(
    concentration_pct: float = 1.0,
    matrix_type: GelMatrixType = "agarose_dna",
) -> tuple[float, float]:
    """Return `(lower_runoff_limit, upper_reptation_limit)` for the given gel matrix and concentration.

    For `agarose_dna` (bp):
      - 0.7% -> ~107 bp .. ~20,000 bp
      - 1.0% -> ~80 bp  .. ~15,000 bp
      - 1.5% -> ~49 bp  .. ~9,250 bp
      - 2.0% -> ~30 bp  .. ~5,700 bp
    """
    if matrix_type == "agarose_dna":
        c = max(0.4, min(3.5, float(concentration_pct)))
        upper = 15000.0 * (10.0 ** (-0.42 * (c - 1.0)))
        lower = 80.0 * (10.0 ** (-0.42 * (c - 1.0)))
        return (round(lower, 1), round(upper, 1))
    if matrix_type == "page_dna":
        return (10.0, 2000.0)
    if matrix_type == "agarose_rna":
        return (100.0, 12000.0)
    return (5.0, 250.0)


def band_resolution_status(
    size: float,
    concentration_pct: float = 1.0,
    matrix_type: GelMatrixType = "agarose_dna",
) -> Literal["in_range", "reptation", "run_off"]:
    """Classify a fragment as `'in_range'`, `'reptation'` (upper compression), or `'run_off'`."""
    lower_lim, upper_lim = gel_resolution_limits(concentration_pct, matrix_type)
    L = float(size)
    if L < lower_lim:
        return "run_off"
    if L > upper_lim:
        return "reptation"
    return "in_range"


def band_diffusion_scale(
    size: float,
    matrix_type: GelMatrixType = "agarose_dna",
) -> float:
    """Return a vertical band-broadening multiplier >= 1.0 modeling faster diffusion of small fragments."""
    if matrix_type != "agarose_dna":
        return 1.0
    L = max(10.0, float(size))
    if L >= 300.0:
        return 1.0
    # Smoothly broaden bands below 300 bp (up to ~1.7x at 30 bp)
    return min(1.75, 1.0 + 0.70 * math.log10(300.0 / L))


def simulate_mobility(
    size: float,
    concentration_pct: float = 1.0,
    matrix_type: GelMatrixType = "agarose_dna",
) -> float:
    """Return fractional vertical migration (0 = well, 1.0 = gel bottom; >1.0 = run off gel).

    For `agarose_dna`, combines a concentration-dependent log-logistic sieving curve
    with an explicit biased-reptation floor `mu_rept(C)` at high MW and run-off
    beyond `1.0` for fragments below the lower resolution limit.
    """
    L = max(1.0, float(size))
    c = max(0.3, min(20.0, float(concentration_pct)))

    if matrix_type == "agarose_dna":
        c_clamped = max(0.4, min(3.5, c))
        log10_l50 = 3.15 - 0.58 * (c_clamped - 1.0)
        k = 1.35 + 0.15 * (c_clamped - 1.0)
        sieve = 1.0 / (1.0 + (L / (10.0 ** log10_l50)) ** k)
        # Explicit biased-reptation floor: non-zero limiting mobility where large DNA compresses
        mu_rept = max(0.03, min(0.14, 0.085 - 0.025 * (c_clamped - 1.0)))
        lower_lim, _upper_lim = gel_resolution_limits(c_clamped, matrix_type)
        if L < lower_lim:
            return 1.0 + 0.15 * math.log10(lower_lim / L)
        sieve_at_lower = 1.0 / (1.0 + (lower_lim / (10.0 ** log10_l50)) ** k)
        return mu_rept + (0.96 - mu_rept) * (sieve / max(1e-6, sieve_at_lower))

    if matrix_type == "page_dna":
        c_clamped = max(4.0, min(20.0, c))
        log10_l50 = 2.60 - 0.08 * (c_clamped - 6.0)
        k = 1.65
        raw = 1.0 / (1.0 + (L / (10.0 ** log10_l50)) ** k)
        return 0.04 + 0.92 * raw

    if matrix_type == "agarose_rna":
        c_clamped = max(0.5, min(2.5, c))
        log10_l50 = 3.25 - 0.52 * (c_clamped - 1.0)
        k = 1.30
        raw = 1.0 / (1.0 + (L / (10.0 ** log10_l50)) ** k)
        return 0.04 + 0.92 * raw

    # sds_page_protein (size in kDa)
    c_clamped = max(6.0, min(18.0, c))
    log10_l50 = 1.75 - 0.05 * (c_clamped - 10.0)
    k = 1.80
    raw = 1.0 / (1.0 + (L / (10.0 ** log10_l50)) ** k)
    return 0.04 + 0.92 * raw


def compute_lane_band_intensities(raw_weights: list[float]) -> list[float]:
    """Scale raw band weights independently per lane so the brightest band equals 1.0."""
    if not raw_weights:
        return []
    max_w = max(raw_weights)
    if max_w <= 0.0:
        return [0.0 for _ in raw_weights]
    return [max(0.0, min(1.0, float(w) / max_w)) for w in raw_weights]


def compute_probe_overlap_span(
    fragment_seq: str,
    probe_seq: str,
    min_seed: int = 10,
) -> int:
    """Compute Southern blot probe overlap span (bp) between `fragment_seq` and `probe_seq`.

    NOTE: For simplicity, Southern blot signal intensity is approximated as the
    distance between the two furthest matching points on the probe (including any
    unmatched bases in between). A future implementation may use a more accurate
    method based on match overlap and effective probe size.
    """
    frag = "".join(
        ch for ch in (fragment_seq or "").upper() if ch in ("A", "C", "G", "T", "U")
    ).replace("U", "T")
    probe = "".join(
        ch for ch in (probe_seq or "").upper() if ch in ("A", "C", "G", "T", "U")
    ).replace("U", "T")
    if not frag or not probe:
        return 0

    p_len = len(probe)
    k = min(max(4, int(min_seed)), p_len)
    if len(frag) < k:
        return 0

    def _span_for_oriented_probe(oriented_probe: str) -> int:
        # Index k-mers of the fragment for O(len(frag) + len(probe)) lookup
        frag_kmers: set[str] = {
            frag[i : i + k] for i in range(len(frag) - k + 1)
        }
        first_pos: int | None = None
        last_end: int = 0
        for p_i in range(len(oriented_probe) - k + 1):
            if oriented_probe[p_i : p_i + k] in frag_kmers:
                if first_pos is None:
                    first_pos = p_i
                last_end = p_i + k
        if first_pos is None:
            return 0
        return max(0, last_end - first_pos)

    fwd_span = _span_for_oriented_probe(probe)
    rc_probe = probe.translate(COMPLEMENT_MAP)[::-1]
    rc_span = _span_for_oriented_probe(rc_probe)
    return max(fwd_span, rc_span)


def build_ladder_lane(ladder: GelLadder) -> GelLane:
    """Convert a GelLadder definition into a renderable GelLane."""
    ref_set = set(ladder.reference_sizes)
    bands: list[GelBand] = []
    for sz in sorted(ladder.sizes, reverse=True):
        is_ref = sz in ref_set
        lbl = format_size_label(sz, ladder.unit)
        bands.append(
            GelBand(
                size=float(sz),
                intensity=1.0 if is_ref else 0.62,
                label=lbl,
                tooltip=f"{ladder.name}: {sz} {ladder.unit}" + (" (reference)" if is_ref else ""),
                is_reference=is_ref,
                meta={"unit": ladder.unit},
            )
        )
    return GelLane(name=ladder.name, bands=bands, is_ladder=True)


def default_custom_ladders_path() -> Path:
    return Path.home() / ".pybioedit" / "custom_ladders.json"


def load_custom_ladders(path: Path | None = None) -> dict[str, GelLadder]:
    """Load user-defined custom gel ladders from JSON."""
    p = path if path is not None else default_custom_ladders_path()
    if not p.exists():
        return {}
    try:
        raw = json.loads(p.read_text(encoding="utf-8"))
        if not isinstance(raw, list):
            return {}
        out: dict[str, GelLadder] = {}
        for item in raw:
            if not isinstance(item, dict):
                continue
            name = str(item.get("name", "")).strip()
            sizes = tuple(sorted({int(x) for x in item.get("sizes", []) if int(x) > 0}, reverse=True))
            if not name or not sizes:
                continue
            refs = tuple(sorted({int(x) for x in item.get("reference_sizes", []) if int(x) in sizes}, reverse=True))
            unit = str(item.get("unit", "bp") or "bp")
            mtype = str(item.get("matrix_type", "agarose_dna") or "agarose_dna")
            if mtype not in ("agarose_dna", "page_dna", "agarose_rna", "sds_page_protein"):
                mtype = "agarose_dna"
            out[name] = GelLadder(
                name=name,
                sizes=sizes,
                reference_sizes=refs,
                unit=unit,
                matrix_type=mtype,  # type: ignore[arg-type]
                builtin=False,
            )
        return out
    except Exception:
        return {}


def save_custom_ladders(
    ladders: dict[str, GelLadder],
    path: Path | None = None,
) -> None:
    """Persist user-defined custom gel ladders to JSON."""
    p = path if path is not None else default_custom_ladders_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    payload = [
        {
            "name": lad.name,
            "sizes": list(lad.sizes),
            "reference_sizes": list(lad.reference_sizes),
            "unit": lad.unit,
            "matrix_type": lad.matrix_type,
        }
        for lad in ladders.values()
        if not lad.builtin
    ]
    p.write_text(json.dumps(payload, indent=2), encoding="utf-8")


def get_all_ladders(custom_path: Path | None = None) -> dict[str, GelLadder]:
    """Return combined dictionary of built-in ladders merged with saved custom ladders."""
    merged = dict(BUILTIN_LADDERS)
    merged.update(load_custom_ladders(custom_path))
    return merged
