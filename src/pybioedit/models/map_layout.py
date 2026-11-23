"""Pure geometry layout solver & restriction enzyme filtering for linear and circular maps."""

from __future__ import annotations

from dataclasses import dataclass, field
import importlib.util
import math
from typing import Literal

from .sequence import (
    COMMON_RESTRICTION_ENZYMES,
    RestrictionSite,
    SequenceAnnotation,
    SequenceRecord,
)

HAS_BIOPYTHON_RESTRICTION: bool = (
    importlib.util.find_spec("Bio") is not None
    and importlib.util.find_spec("Bio.Restriction") is not None
)


def filter_restriction_sites(
    record: SequenceRecord,
    cutter_mode: Literal["unique", "dual", "all"] = "unique",
    overhang_filter: Literal["all", "5'", "3'", "blunt"] = "all",
    include_methylation_blocked: bool = False,
    enzyme_names: set[str] | None = None,
    use_biopython: bool = False,
) -> list[RestrictionSite]:
    """Scan and filter restriction sites on a nucleic acid SequenceRecord."""
    if record.is_toggled_protein:
        return []

    clean_seq = record.ungapped_sequence_str.upper()
    n = len(clean_seq)
    if n == 0:
        return []

    raw_sites: list[RestrictionSite] = []
    if use_biopython and HAS_BIOPYTHON_RESTRICTION:
        try:
            from Bio import Restriction
            from Bio.Seq import Seq

            rb = (
                Restriction.RestrictionBatch(sorted(enzyme_names))
                if enzyme_names
                else Restriction.CommOnly
            )
            ana = Restriction.Analysis(rb, Seq(clean_seq), linear=(record.topology != "circular"))
            hits = ana.full()
            for enz_cls, cut_positions in hits.items():
                enz_name = str(enz_cls)
                recog = str(getattr(enz_cls, "site", ""))
                ovh_raw = str(getattr(enz_cls, "overhang", ""))
                if "5'" in ovh_raw:
                    ovh: Literal["5'", "3'", "blunt"] = "5'"
                elif "3'" in ovh_raw:
                    ovh = "3'"
                else:
                    ovh = "blunt"
                fst5 = int(getattr(enz_cls, "fst5", 1) or 1)
                fst3 = int(getattr(enz_cls, "fst3", 1) or 1)
                for cut_1 in cut_positions:
                    c1 = int(cut_1)
                    s_1 = ((c1 - fst5) % n) + 1
                    e_1 = ((s_1 + len(recog) - 2) % n) + 1 if recog else s_1
                    cut_b = ((s_1 + fst3 - 2) % n) + 1
                    raw_sites.append(
                        RestrictionSite(
                            enzyme=enz_name,
                            recognition_seq=recog,
                            site_start=s_1,
                            site_end=e_1,
                            cut_top=c1,
                            cut_bottom=cut_b,
                            overhang=ovh,
                            is_methylation_blocked=False,
                        )
                    )
            raw_sites.sort(key=lambda st: (st.site_start, st.enzyme))
        except Exception:
            raw_sites = record.find_restriction_sites()
    else:
        raw_sites = record.find_restriction_sites(COMMON_RESTRICTION_ENZYMES)

    if enzyme_names is not None:
        allowed = {e.lower() for e in enzyme_names}
        raw_sites = [s for s in raw_sites if s.enzyme.lower() in allowed]

    if not include_methylation_blocked:
        raw_sites = [s for s in raw_sites if not s.is_methylation_blocked]

    if overhang_filter != "all":
        raw_sites = [s for s in raw_sites if s.overhang == overhang_filter]

    counts_by_enz: dict[str, int] = {}
    for s in raw_sites:
        counts_by_enz[s.enzyme] = counts_by_enz.get(s.enzyme, 0) + 1

    if cutter_mode == "unique":
        filtered = [s for s in raw_sites if counts_by_enz.get(s.enzyme, 0) == 1]
    elif cutter_mode == "dual":
        filtered = [s for s in raw_sites if counts_by_enz.get(s.enzyme, 0) == 2]
    else:
        filtered = raw_sites

    filtered.sort(key=lambda st: (st.cut_top, st.enzyme))
    return filtered


@dataclass
class MapFeatureArc:
    """Layout geometry for a single feature on a circular plasmid map."""

    ann_index: int
    label: str
    name: str
    category: str
    color: str
    strand: str | None
    lane: int
    start_bp: int
    end_bp: int
    start_deg: float
    sweep_deg: float
    inner_radius: float
    outer_radius: float
    segments_deg: list[tuple[float, float]] = field(default_factory=list)
    label_angle_deg: float = 0.0
    label_radius: float = 0.0
    label_x: float = 0.0
    label_y: float = 0.0
    label_anchor: str = "w"


@dataclass
class MapEnzymeTick:
    """Layout geometry for a restriction enzyme cut site on circular or linear maps."""

    site: RestrictionSite
    label: str
    angle_deg: float = 0.0
    x_inner: float = 0.0
    y_inner: float = 0.0
    x_outer: float = 0.0
    y_outer: float = 0.0
    label_x: float = 0.0
    label_y: float = 0.0
    label_anchor: str = "w"


@dataclass
class CircularMapLayout:
    """Complete precomputed geometry for a circular plasmid schematic."""

    title: str
    seq_length: int
    center_x: float
    center_y: float
    backbone_radius: float
    features: list[MapFeatureArc]
    enzyme_ticks: list[MapEnzymeTick]
    ruler_ticks: list[tuple[int, float, float, float, float, float]]


@dataclass
class LinearFeatureBox:
    """Layout geometry for a single feature on a linear schematic."""

    ann_index: int
    label: str
    name: str
    category: str
    color: str
    strand: str | None
    lane: int
    start_bp: int
    end_bp: int
    x0: float
    x1: float
    y0: float
    y1: float
    segment_boxes: list[tuple[float, float]] = field(default_factory=list)


@dataclass
class LinearMapLayout:
    """Complete precomputed geometry for a linear nucleic acid feature schematic."""

    title: str
    seq_length: int
    x_start: float
    x_end: float
    backbone_y: float
    features: list[LinearFeatureBox]
    enzyme_ticks: list[MapEnzymeTick]
    ruler_ticks: list[tuple[int, float, float, float]]


def _bp_to_clockwise_deg(bp_pos: float, seq_len: int) -> float:
    if seq_len <= 0:
        return 0.0
    frac = max(0.0, min(1.0, (bp_pos - 1.0) / float(seq_len)))
    return frac * 360.0


def _deg_to_xy(cx: float, cy: float, radius: float, cw_deg: float) -> tuple[float, float]:
    rad = math.radians(cw_deg - 90.0)
    return (cx + radius * math.cos(rad), cy + radius * math.sin(rad))


def _assign_feature_lanes(
    annotations: list[SequenceAnnotation], seq_len: int
) -> list[tuple[int, SequenceAnnotation, list[tuple[int, int]], int]]:
    items: list[tuple[int, SequenceAnnotation, list[tuple[int, int]], int, int]] = []
    for idx, ann in enumerate(annotations):
        segs = ann.resolved_segments(seq_len)
        if not segs:
            continue
        span_s = min(s for s, _ in segs)
        span_e = max(e for _, e in segs)
        items.append((idx, ann, segs, span_s, span_e))

    items.sort(key=lambda t: (t[3], -(t[4] - t[3])))
    lane_ends: list[int] = []
    placed: list[tuple[int, SequenceAnnotation, list[tuple[int, int]], int]] = []

    for idx, ann, segs, span_s, span_e in items:
        chosen = None
        for lane_i, last_end in enumerate(lane_ends):
            if span_s > last_end + 1:
                chosen = lane_i
                lane_ends[lane_i] = span_e
                break
        if chosen is None:
            chosen = len(lane_ends)
            lane_ends.append(span_e)
        placed.append((idx, ann, segs, chosen))
    return placed


def _choose_ruler_step(seq_len: int) -> int:
    if seq_len <= 0:
        return 100
    raw = max(1, seq_len // 10)
    mag = 10 ** int(math.floor(math.log10(raw)))
    for mult in (1, 2, 5, 10):
        step = mult * mag
        if seq_len / step <= 14:
            return step
    return raw


def build_circular_map_layout(
    record: SequenceRecord,
    width: float = 860.0,
    height: float = 640.0,
    sites: list[RestrictionSite] | None = None,
) -> CircularMapLayout:
    seq_len = max(1, record.ungapped_length)
    cx = width / 2.0
    cy = height / 2.0
    min_dim = max(240.0, min(width, height))
    backbone_r = min_dim * 0.27
    ring_step = max(12.0, min(20.0, min_dim * 0.026))
    ring_thick = ring_step * 0.72

    placed = _assign_feature_lanes(record.annotations, seq_len)
    feature_arcs: list[MapFeatureArc] = []

    for ann_idx, ann, segs, lane in placed:
        if ann.strand == "-":
            r_out = backbone_r - 6.0 - lane * ring_step
            r_in = max(28.0, r_out - ring_thick)
        else:
            r_in = backbone_r + 6.0 + lane * ring_step
            r_out = r_in + ring_thick

        seg_degs: list[tuple[float, float]] = []
        for s_bp, e_bp in segs:
            d0 = _bp_to_clockwise_deg(float(s_bp), seq_len)
            span_bp = max(1, e_bp - s_bp + 1)
            sweep = min(359.5, (span_bp / float(seq_len)) * 360.0)
            seg_degs.append((d0, sweep))

        if ann.wrap_around and len(segs) >= 2:
            start_bp = segs[0][0]
            end_bp = segs[-1][1]
            start_deg = seg_degs[0][0]
            total_bp = sum(e - s + 1 for s, e in segs)
            sweep_deg = min(359.5, (total_bp / float(seq_len)) * 360.0)
        else:
            start_bp = segs[0][0]
            end_bp = segs[-1][1]
            start_deg = seg_degs[0][0]
            end_deg = seg_degs[-1][0] + seg_degs[-1][1]
            sweep_deg = max(1.0, min(359.5, end_deg - start_deg))

        mid_deg = (start_deg + sweep_deg / 2.0) % 360.0
        lbl_r = backbone_r + 22.0 + (lane + 1) * ring_step
        lx, ly = _deg_to_xy(cx, cy, lbl_r, mid_deg)
        anchor = "w" if 0.0 <= mid_deg < 180.0 else "e"

        feature_arcs.append(
            MapFeatureArc(
                ann_index=ann_idx,
                label=ann.label or ann.name,
                name=ann.name or ann.label,
                category=ann.category,
                color=ann.color or "#1565c0",
                strand=ann.strand,
                lane=lane,
                start_bp=start_bp,
                end_bp=end_bp,
                start_deg=start_deg,
                sweep_deg=sweep_deg,
                inner_radius=r_in,
                outer_radius=r_out,
                segments_deg=seg_degs,
                label_angle_deg=mid_deg,
                label_radius=lbl_r,
                label_x=lx,
                label_y=ly,
                label_anchor=anchor,
            )
        )

    max_lane = max((f.lane for f in feature_arcs), default=0)
    tick_r_in = backbone_r
    tick_r_out = backbone_r + 16.0 + (max_lane + 1) * ring_step
    enzyme_ticks: list[MapEnzymeTick] = []
    for site in sites or []:
        deg = _bp_to_clockwise_deg(float(site.cut_top), seq_len)
        x0, y0 = _deg_to_xy(cx, cy, tick_r_in, deg)
        x1, y1 = _deg_to_xy(cx, cy, tick_r_out, deg)
        lx, ly = _deg_to_xy(cx, cy, tick_r_out + 10.0, deg)
        anchor = "w" if 0.0 <= deg < 180.0 else "e"
        enzyme_ticks.append(
            MapEnzymeTick(
                site=site,
                label=f"{site.enzyme} ({site.cut_top})",
                angle_deg=deg,
                x_inner=x0,
                y_inner=y0,
                x_outer=x1,
                y_outer=y1,
                label_x=lx,
                label_y=ly,
                label_anchor=anchor,
            )
        )

    for side in ("w", "e"):
        side_ticks = [t for t in enzyme_ticks if t.label_anchor == side]
        side_ticks.sort(key=lambda t: t.label_y)
        min_gap = 13.0
        for i in range(1, len(side_ticks)):
            if side_ticks[i].label_y - side_ticks[i - 1].label_y < min_gap:
                side_ticks[i].label_y = side_ticks[i - 1].label_y + min_gap

    step = _choose_ruler_step(seq_len)
    ruler_ticks: list[tuple[int, float, float, float, float, float]] = []
    positions = [1] + list(range(step, seq_len, step))
    for bp in positions:
        deg = _bp_to_clockwise_deg(float(bp), seq_len)
        rx0, ry0 = _deg_to_xy(cx, cy, backbone_r - 5.0, deg)
        rx1, ry1 = _deg_to_xy(cx, cy, backbone_r, deg)
        ruler_ticks.append((bp, rx0, ry0, rx1, ry1, deg))

    return CircularMapLayout(
        title=record.name,
        seq_length=seq_len,
        center_x=cx,
        center_y=cy,
        backbone_radius=backbone_r,
        features=feature_arcs,
        enzyme_ticks=enzyme_ticks,
        ruler_ticks=ruler_ticks,
    )


def build_linear_map_layout(
    record: SequenceRecord,
    width: float = 920.0,
    height: float = 480.0,
    sites: list[RestrictionSite] | None = None,
) -> LinearMapLayout:
    seq_len = max(1, record.ungapped_length)
    x_start = 70.0
    x_end = max(x_start + 200.0, width - 70.0)
    span_px = x_end - x_start
    backbone_y = height * 0.56
    track_h = 18.0
    track_gap = 6.0

    def bp_to_x(bp: float) -> float:
        frac = max(0.0, min(1.0, (bp - 1.0) / float(seq_len)))
        return x_start + frac * span_px

    placed = _assign_feature_lanes(record.annotations, seq_len)
    boxes: list[LinearFeatureBox] = []

    for ann_idx, ann, segs, lane in placed:
        if ann.strand == "-":
            y0 = backbone_y + 12.0 + lane * (track_h + track_gap)
            y1 = y0 + track_h
        else:
            y1 = backbone_y - 12.0 - lane * (track_h + track_gap)
            y0 = y1 - track_h

        seg_boxes: list[tuple[float, float]] = []
        for s_bp, e_bp in segs:
            sx0 = bp_to_x(float(s_bp))
            sx1 = max(sx0 + 3.0, bp_to_x(float(e_bp + 1)))
            seg_boxes.append((sx0, sx1))

        bx0 = min(b[0] for b in seg_boxes)
        bx1 = max(b[1] for b in seg_boxes)
        boxes.append(
            LinearFeatureBox(
                ann_index=ann_idx,
                label=ann.label or ann.name,
                name=ann.name or ann.label,
                category=ann.category,
                color=ann.color or "#1565c0",
                strand=ann.strand,
                lane=lane,
                start_bp=segs[0][0],
                end_bp=segs[-1][1],
                x0=bx0,
                x1=bx1,
                y0=y0,
                y1=y1,
                segment_boxes=seg_boxes,
            )
        )

    max_pos_lane = max((b.lane for b in boxes if b.strand != "-"), default=0)
    top_track_y = backbone_y - 12.0 - (max_pos_lane + 1) * (track_h + track_gap)
    enzyme_ticks: list[MapEnzymeTick] = []
    for idx, site in enumerate(sites or []):
        tx = bp_to_x(float(site.cut_top))
        stagger = (idx % 3) * 14.0
        lbl_y = max(24.0, top_track_y - 14.0 - stagger)
        enzyme_ticks.append(
            MapEnzymeTick(
                site=site,
                label=f"{site.enzyme} ({site.cut_top})",
                x_inner=tx,
                y_inner=backbone_y,
                x_outer=tx,
                y_outer=lbl_y + 4.0,
                label_x=tx,
                label_y=lbl_y,
                label_anchor="center",
            )
        )

    step = _choose_ruler_step(seq_len)
    ruler_ticks: list[tuple[int, float, float, float]] = []
    positions = [1] + list(range(step, seq_len, step)) + [seq_len]
    seen_bp: set[int] = set()
    for bp in positions:
        if bp in seen_bp:
            continue
        seen_bp.add(bp)
        rx = bp_to_x(float(bp))
        ruler_ticks.append((bp, rx, backbone_y - 4.0, backbone_y + 5.0))

    return LinearMapLayout(
        title=record.name,
        seq_length=seq_len,
        x_start=x_start,
        x_end=x_end,
        backbone_y=backbone_y,
        features=boxes,
        enzyme_ticks=enzyme_ticks,
        ruler_ticks=ruler_ticks,
    )
