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
    leader_x0: float = 0.0
    leader_y0: float = 0.0
    leader_elbow_x: float = 0.0
    leader_elbow_y: float = 0.0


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
    label_x: float = 0.0
    label_y: float = 0.0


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


def _resolve_vertical_rail_positions(
    targets: list[float],
    min_gap: float,
    y_min: float,
    y_max: float,
) -> list[float]:
    """Bidirectional collision solver keeping sorted vertical labels spaced by >= min_gap.

    Inputs must be pre-sorted in ascending order. Returns resolved Y positions
    of identical length, centered symmetrically if total span exceeds [y_min, y_max].
    """
    n = len(targets)
    if n == 0:
        return []
    if n == 1:
        return [max(y_min, min(y_max, targets[0]))]

    total_needed = (n - 1) * min_gap
    avail = max(0.0, y_max - y_min)
    if total_needed >= avail:
        mid = (y_min + y_max) / 2.0
        start = mid - total_needed / 2.0
        return [start + i * min_gap for i in range(n)]

    # Forward pass: push down from y_min
    ys = [max(y_min, targets[0])]
    for i in range(1, n):
        ys.append(max(targets[i], ys[i - 1] + min_gap))

    # Backward pass: clamp to y_max and push up
    if ys[-1] > y_max:
        ys[-1] = y_max
        for i in range(n - 2, -1, -1):
            if ys[i] > ys[i + 1] - min_gap:
                ys[i] = ys[i + 1] - min_gap

    # Gentle relaxation toward original targets where slack permits
    for i in range(n):
        lo = y_min if i == 0 else (ys[i - 1] + min_gap)
        hi = y_max if i == n - 1 else (ys[i + 1] - min_gap)
        if lo <= hi:
            ys[i] = max(lo, min(hi, targets[i]))
    return ys


def _pack_horizontal_label_rows(
    items: list[tuple[float, float, int]],
    pad_x: float = 6.0,
) -> dict[int, int]:
    """Pack `(x_center, width_px, item_key)` into non-overlapping horizontal rows (0-based)."""
    ordered = sorted(items, key=lambda t: (t[0] - t[1] / 2.0, t[0]))
    row_ends: list[float] = []
    assigned: dict[int, int] = {}
    for xc, w, key in ordered:
        x0 = xc - w / 2.0
        x1 = xc + w / 2.0
        placed_row = None
        for r_idx, last_x1 in enumerate(row_ends):
            if x0 >= last_x1 + pad_x:
                row_ends[r_idx] = x1
                placed_row = r_idx
                break
        if placed_row is None:
            placed_row = len(row_ends)
            row_ends.append(x1)
        assigned[key] = placed_row
    return assigned


def build_circular_map_layout(
    record: SequenceRecord,
    width: float = 820.0,
    height: float = 620.0,
    sites: list[RestrictionSite] | None = None,
    visible_feature_indices: set[int] | None = None,
) -> CircularMapLayout:
    seq_len = max(1, record.ungapped_length)
    cx = width / 2.0
    cy = height / 2.0
    # Reserve horizontal space for left/right non-overlapping label rails
    rail_margin = min(155.0, width * 0.22)
    max_r_horiz = max(64.0, (width / 2.0) - rail_margin - 44.0)
    max_r_vert = max(64.0, (height / 2.0) - 96.0)
    backbone_r = max(64.0, min(max_r_horiz, max_r_vert))
    ring_w = 13.0
    ring_step = 18.0

    if visible_feature_indices is not None:
        indexed_anns = [
            (idx, ann)
            for idx, ann in enumerate(record.annotations)
            if idx in visible_feature_indices
        ]
    else:
        indexed_anns = list(enumerate(record.annotations))

    # Assign lanes using filtered annotations while preserving original ann_index
    placed_local = _assign_feature_lanes([ann for _i, ann in indexed_anns], seq_len)
    feature_arcs: list[MapFeatureArc] = []

    for local_i, ann, segs, lane in placed_local:
        ann_idx = indexed_anns[local_i][0]
        r_in = backbone_r + 10.0 + lane * ring_step
        r_out = r_in + ring_w
        seg_degs: list[tuple[float, float]] = []
        for s_bp, e_bp in segs:
            s_deg = _bp_to_clockwise_deg(float(s_bp), seq_len)
            sw_deg = max(1.0, ((e_bp - s_bp + 1) / float(seq_len)) * 360.0)
            seg_degs.append((s_deg, sw_deg))

        start_bp = segs[0][0]
        end_bp = segs[-1][1]
        start_deg = seg_degs[0][0]
        sweep_deg = max(1.2, ((end_bp - start_bp + 1) / float(seq_len)) * 360.0)
        mid_deg = (start_deg + sweep_deg / 2.0) % 360.0
        anchor = "w" if 0.0 <= mid_deg < 180.0 else "e"

        lx0, ly0 = _deg_to_xy(cx, cy, r_out, mid_deg)
        elbow_r = r_out + 12.0
        ex, ey = _deg_to_xy(cx, cy, elbow_r, mid_deg)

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
                label_radius=elbow_r + 10.0,
                label_x=ex,
                label_y=ey,
                label_anchor=anchor,
                leader_x0=lx0,
                leader_y0=ly0,
                leader_elbow_x=ex,
                leader_elbow_y=ey,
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
        lx, ly = _deg_to_xy(cx, cy, tick_r_out + 12.0, deg)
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

    # Unified non-overlapping side-rail solver for BOTH feature labels and enzyme labels
    right_rail_x = min(width - 120.0, cx + tick_r_out + 22.0)
    left_rail_x = max(120.0, cx - tick_r_out - 22.0)
    y_min = 18.0
    y_max = max(y_min + 40.0, height - 18.0)
    min_gap = 15.0

    for side in ("w", "e"):
        rail_x = right_rail_x if side == "w" else left_rail_x
        pool: list[tuple[float, str, object]] = []
        for feat in feature_arcs:
            if feat.label_anchor == side:
                # Re-anchor elbow at tick_r_out so leader lines fan out cleanly
                ex, ey = _deg_to_xy(cx, cy, max(feat.outer_radius + 8.0, tick_r_out - 2.0), feat.label_angle_deg)
                feat.leader_elbow_x = ex
                feat.leader_elbow_y = ey
                pool.append((ey, "feat", feat))
        for tk_item in enzyme_ticks:
            if tk_item.label_anchor == side:
                pool.append((tk_item.y_outer, "enz", tk_item))

        pool.sort(key=lambda item: item[0])
        resolved_ys = _resolve_vertical_rail_positions(
            [item[0] for item in pool],
            min_gap=min_gap,
            y_min=y_min,
            y_max=y_max,
        )
        for (_orig_y, kind, obj), new_y in zip(pool, resolved_ys):
            if kind == "feat":
                f_obj: MapFeatureArc = obj  # type: ignore[assignment]
                f_obj.label_x = rail_x
                f_obj.label_y = new_y
            else:
                t_obj: MapEnzymeTick = obj  # type: ignore[assignment]
                t_obj.label_x = rail_x
                t_obj.label_y = new_y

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
    visible_feature_indices: set[int] | None = None,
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

    if visible_feature_indices is not None:
        indexed_anns = [
            (idx, ann)
            for idx, ann in enumerate(record.annotations)
            if idx in visible_feature_indices
        ]
    else:
        indexed_anns = list(enumerate(record.annotations))

    placed_local = _assign_feature_lanes([ann for _i, ann in indexed_anns], seq_len)
    boxes: list[LinearFeatureBox] = []

    for local_i, ann, segs, lane in placed_local:
        ann_idx = indexed_anns[local_i][0]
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
        xc = (bx0 + bx1) / 2.0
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
                label_x=xc,
                label_y=y0 - 4.0 if ann.strand != "-" else y1 + 12.0,
            )
        )

    # Pack feature labels horizontally per strand so adjacent labels never overlap
    pos_boxes = [b for b in boxes if b.strand != "-"]
    neg_boxes = [b for b in boxes if b.strand == "-"]

    pos_rows = _pack_horizontal_label_rows(
        [(b.label_x, max(30.0, len(b.label) * 6.5 + 8.0), i) for i, b in enumerate(pos_boxes)]
    )
    max_pos_box_top = min((b.y0 for b in pos_boxes), default=backbone_y - 12.0)
    for i, b in enumerate(pos_boxes):
        row = pos_rows.get(i, 0)
        b.label_y = max(36.0, max_pos_box_top - 6.0 - row * 14.0)

    neg_rows = _pack_horizontal_label_rows(
        [(b.label_x, max(30.0, len(b.label) * 6.5 + 8.0), i) for i, b in enumerate(neg_boxes)]
    )
    max_neg_box_bot = max((b.y1 for b in neg_boxes), default=backbone_y + 12.0)
    for i, b in enumerate(neg_boxes):
        row = neg_rows.get(i, 0)
        b.label_y = min(height - 10.0, max_neg_box_bot + 14.0 + row * 14.0)

    # Pack enzyme tick labels above the highest positive feature label row
    highest_pos_lbl = min((b.label_y for b in pos_boxes), default=backbone_y - 24.0)
    enz_base_y = highest_pos_lbl - 18.0
    enz_items = []
    site_list = list(sites or [])
    for idx, site in enumerate(site_list):
        tx = bp_to_x(float(site.cut_top))
        lbl = f"{site.enzyme} ({site.cut_top})"
        enz_items.append((tx, max(36.0, len(lbl) * 6.0 + 8.0), idx))
    enz_rows = _pack_horizontal_label_rows(enz_items)

    enzyme_ticks: list[MapEnzymeTick] = []
    for idx, site in enumerate(site_list):
        tx = bp_to_x(float(site.cut_top))
        row = enz_rows.get(idx, 0)
        lbl_y = max(24.0, enz_base_y - row * 14.0)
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
