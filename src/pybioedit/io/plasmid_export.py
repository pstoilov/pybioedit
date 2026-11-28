"""Toolkit-agnostic vector SVG renderer for circular and linear plasmid/feature maps."""

from __future__ import annotations

import math
from typing import Literal
from xml.sax.saxutils import escape as xml_escape

from ..models import (
    CircularMapLayout,
    LinearMapLayout,
    RestrictionSite,
    SequenceRecord,
    build_circular_map_layout,
    build_linear_map_layout,
    filter_restriction_sites,
)


def _deg_to_xy(cx: float, cy: float, radius: float, cw_deg: float) -> tuple[float, float]:
    rad = math.radians(cw_deg - 90.0)
    return (cx + radius * math.cos(rad), cy + radius * math.sin(rad))


def _arc_polygon_points(
    cx: float,
    cy: float,
    r_in: float,
    r_out: float,
    start_deg: float,
    sweep_deg: float,
    strand: str | None = None,
    point_start: bool = False,
    point_end: bool = False,
) -> list[float]:
    sweep = max(0.6, min(359.5, sweep_deg))
    tip_deg = min(sweep * 0.42, 7.5)
    body_start = start_deg + (tip_deg if (point_start and strand == "-") else 0.0)
    body_end = (start_deg + sweep) - (tip_deg if (point_end and strand == "+") else 0.0)
    if body_end < body_start:
        body_start = start_deg
        body_end = start_deg + sweep

    steps = max(4, int(abs(body_end - body_start) / 3.0) + 1)
    pts: list[float] = []

    if point_start and strand == "-":
        px, py = _deg_to_xy(cx, cy, (r_in + r_out) / 2.0, start_deg)
        pts.extend([px, py])

    for i in range(steps + 1):
        d = body_start + (body_end - body_start) * (i / float(steps))
        x, y = _deg_to_xy(cx, cy, r_out, d)
        pts.extend([x, y])

    if point_end and strand == "+":
        px, py = _deg_to_xy(cx, cy, (r_in + r_out) / 2.0, start_deg + sweep)
        pts.extend([px, py])

    for i in range(steps, -1, -1):
        d = body_start + (body_end - body_start) * (i / float(steps))
        x, y = _deg_to_xy(cx, cy, r_in, d)
        pts.extend([x, y])

    return pts


def _linear_box_polygon_points(
    x0: float,
    y0: float,
    x1: float,
    y1: float,
    strand: str | None = None,
    point_left: bool = False,
    point_right: bool = False,
) -> list[float]:
    mid_y = (y0 + y1) / 2.0
    tip_w = min(9.0, max(4.0, (x1 - x0) * 0.4))
    if point_right and strand == "+" and (x1 - x0) > tip_w:
        return [x0, y0, x1 - tip_w, y0, x1, mid_y, x1 - tip_w, y1, x0, y1]
    if point_left and strand == "-" and (x1 - x0) > tip_w:
        return [x0, mid_y, x0 + tip_w, y0, x1, y0, x1, y1, x0 + tip_w, y1]
    return [x0, y0, x1, y0, x1, y1, x0, y1]


def _format_feature_coords(ann, seq_len: int) -> tuple[str, int]:
    segs = ann.resolved_segments(seq_len)
    if len(segs) > 1:
        coord_str = ", ".join(f"{s}..{e}" for s, e in segs)
        total_len = sum(max(0, e - s + 1) for s, e in segs)
    elif segs:
        s, e = segs[0]
        coord_str = f"{s}..{e}"
        total_len = max(0, e - s + 1)
    else:
        coord_str = f"{ann.start}..{ann.end}"
        total_len = max(0, ann.end - ann.start + 1)
    return coord_str, total_len


def render_plasmid_map_svg(
    record: SequenceRecord,
    map_mode: Literal["circular", "linear"] = "circular",
    width: int = 920,
    height: int = 660,
    cutter_mode: Literal["unique", "dual", "all"] = "unique",
    overhang_filter: Literal["all", "5'", "3'", "blunt"] = "all",
    include_methylation_blocked: bool = False,
    show_enzymes: bool = True,
    visible_feature_indices: set[int] | None = None,
    table_feature_indices: set[int] | None = None,
    selected_sites: list[RestrictionSite] | None = None,
    non_cutting_enzymes: list[str] | None = None,
    include_feature_table: bool = False,
) -> str:
    if not show_enzymes:
        sites: list[RestrictionSite] = []
    elif selected_sites is not None:
        sites = list(selected_sites)
    else:
        sites = filter_restriction_sites(
            record,
            cutter_mode=cutter_mode,
            overhang_filter=overhang_filter,
            include_methylation_blocked=include_methylation_blocked,
        )

    # Determine table rows & extra SVG height if include_feature_table is enabled
    table_anns = []
    if include_feature_table:
        for idx, ann in enumerate(record.annotations):
            if table_feature_indices is None or idx in table_feature_indices:
                table_anns.append(ann)

    non_cutters = sorted(non_cutting_enzymes or [], key=lambda s: s.lower())
    extra_h = 0
    if include_feature_table and (table_anns or non_cutters):
        extra_h += 24
        if table_anns:
            extra_h += 26 + len(table_anns) * 18 + 14
        if non_cutters:
            # Estimate wrapped lines (~85 chars per line)
            joined = ", ".join(non_cutters)
            n_wrap = max(1, (len(joined) + 84) // 85)
            extra_h += 24 + n_wrap * 16 + 14

    total_h = height + extra_h
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{total_h}" viewBox="0 0 {width} {total_h}">',
        f'  <rect x="0" y="0" width="{width}" height="{total_h}" fill="#ffffff"/>',
    ]

    if map_mode == "circular":
        layout: CircularMapLayout = build_circular_map_layout(
            record,
            width=float(width),
            height=float(height),
            sites=sites,
            visible_feature_indices=visible_feature_indices,
        )
        cx, cy, r_bb = layout.center_x, layout.center_y, layout.backbone_radius
        lines.append(
            f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r_bb:.1f}" fill="none" stroke="#37474f" stroke-width="2.2"/>'
        )
        lines.append(
            f'  <text x="{cx:.1f}" y="{cy - 8:.1f}" text-anchor="middle" font-family="sans-serif" font-size="14" font-weight="bold" fill="#111111">{xml_escape(layout.title)}</text>'
        )
        lines.append(
            f'  <text x="{cx:.1f}" y="{cy + 12:.1f}" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#546e7a">{layout.seq_length} bp ({record.topology})</text>'
        )
        for bp, rx0, ry0, rx1, ry1, deg in layout.ruler_ticks:
            lines.append(
                f'  <line x1="{rx0:.1f}" y1="{ry0:.1f}" x2="{rx1:.1f}" y2="{ry1:.1f}" stroke="#607d8b" stroke-width="1"/>'
            )
            tx, ty = _deg_to_xy(cx, cy, r_bb - 15.0, deg)
            lines.append(
                f'  <text x="{tx:.1f}" y="{ty + 3:.1f}" text-anchor="middle" font-family="sans-serif" font-size="8" fill="#455a64">{bp}</text>'
            )

        for feat in layout.features:
            n_segs = len(feat.segments_deg)
            for s_idx, (s_deg, sw_deg) in enumerate(feat.segments_deg):
                pts = _arc_polygon_points(
                    cx,
                    cy,
                    feat.inner_radius,
                    feat.outer_radius,
                    s_deg,
                    sw_deg,
                    strand=feat.strand,
                    point_start=(s_idx == 0),
                    point_end=(s_idx == n_segs - 1),
                )
                pts_str = " ".join(
                    f"{pts[i]:.1f},{pts[i + 1]:.1f}" for i in range(0, len(pts), 2)
                )
                lines.append(
                    f'  <polygon points="{pts_str}" fill="{xml_escape(feat.color)}" stroke="#212121" stroke-width="0.6"/>'
                )
            lines.append(
                f'  <polyline points="{feat.leader_x0:.1f},{feat.leader_y0:.1f} {feat.leader_elbow_x:.1f},{feat.leader_elbow_y:.1f} {feat.label_x:.1f},{feat.label_y:.1f}" fill="none" stroke="{xml_escape(feat.color)}" stroke-width="0.9"/>'
            )
            anchor_svg = "start" if feat.label_anchor == "w" else "end"
            lbl_pad = 3.0 if feat.label_anchor == "w" else -3.0
            lines.append(
                f'  <text x="{feat.label_x + lbl_pad:.1f}" y="{feat.label_y + 3:.1f}" text-anchor="{anchor_svg}" font-family="sans-serif" font-size="10" font-weight="bold" fill="{xml_escape(feat.color)}">{xml_escape(feat.label)}</text>'
            )

        for tk_item in layout.enzyme_ticks:
            lines.append(
                f'  <line x1="{tk_item.x_inner:.1f}" y1="{tk_item.y_inner:.1f}" x2="{tk_item.x_outer:.1f}" y2="{tk_item.y_outer:.1f}" stroke="#8e24aa" stroke-width="1" stroke-dasharray="2,2"/>'
            )
            lines.append(
                f'  <line x1="{tk_item.x_outer:.1f}" y1="{tk_item.y_outer:.1f}" x2="{tk_item.label_x:.1f}" y2="{tk_item.label_y:.1f}" stroke="#8e24aa" stroke-width="0.8"/>'
            )
            anchor_svg = "start" if tk_item.label_anchor == "w" else "end"
            lbl_pad = 3.0 if tk_item.label_anchor == "w" else -3.0
            lines.append(
                f'  <text x="{tk_item.label_x + lbl_pad:.1f}" y="{tk_item.label_y + 3:.1f}" text-anchor="{anchor_svg}" font-family="sans-serif" font-size="9" fill="#4a148c">{xml_escape(tk_item.label)}</text>'
            )
    else:
        lin: LinearMapLayout = build_linear_map_layout(
            record,
            width=float(width),
            height=float(height),
            sites=sites,
            visible_feature_indices=visible_feature_indices,
        )
        lines.append(
            f'  <text x="{lin.x_start:.1f}" y="26" font-family="sans-serif" font-size="14" font-weight="bold" fill="#111111">{xml_escape(lin.title)} ({lin.seq_length} bp, {record.topology})</text>'
        )
        lines.append(
            f'  <line x1="{lin.x_start:.1f}" y1="{lin.backbone_y:.1f}" x2="{lin.x_end:.1f}" y2="{lin.backbone_y:.1f}" stroke="#37474f" stroke-width="2.5"/>'
        )
        for bp, rx, ry0, ry1 in lin.ruler_ticks:
            lines.append(
                f'  <line x1="{rx:.1f}" y1="{ry0:.1f}" x2="{rx:.1f}" y2="{ry1:.1f}" stroke="#546e7a" stroke-width="1"/>'
            )
            lines.append(
                f'  <text x="{rx:.1f}" y="{ry1 + 12:.1f}" text-anchor="middle" font-family="sans-serif" font-size="8" fill="#455a64">{bp}</text>'
            )
        for box in lin.features:
            n_segs = len(box.segment_boxes)
            if n_segs > 1:
                mid_y = (box.y0 + box.y1) / 2.0
                lines.append(
                    f'  <line x1="{box.x0:.1f}" y1="{mid_y:.1f}" x2="{box.x1:.1f}" y2="{mid_y:.1f}" stroke="{xml_escape(box.color)}" stroke-width="1.5" stroke-dasharray="3,2"/>'
                )
            for s_idx, (sx0, sx1) in enumerate(box.segment_boxes):
                pts = _linear_box_polygon_points(
                    sx0,
                    box.y0,
                    sx1,
                    box.y1,
                    strand=box.strand,
                    point_left=(s_idx == 0),
                    point_right=(s_idx == n_segs - 1),
                )
                pts_str = " ".join(
                    f"{pts[i]:.1f},{pts[i + 1]:.1f}" for i in range(0, len(pts), 2)
                )
                lines.append(
                    f'  <polygon points="{pts_str}" fill="{xml_escape(box.color)}" stroke="#212121" stroke-width="0.6"/>'
                )
            lx = box.label_x if box.label_x else (box.x0 + box.x1) / 2.0
            ly = box.label_y if box.label_y else (box.y0 - 3.0)
            if box.strand != "-" and ly < box.y0 - 8.0:
                lines.append(
                    f'  <line x1="{lx:.1f}" y1="{box.y0:.1f}" x2="{lx:.1f}" y2="{ly + 2.0:.1f}" stroke="{xml_escape(box.color)}" stroke-width="0.7" stroke-dasharray="2,2"/>'
                )
            elif box.strand == "-" and ly > box.y1 + 14.0:
                lines.append(
                    f'  <line x1="{lx:.1f}" y1="{box.y1:.1f}" x2="{lx:.1f}" y2="{ly - 9.0:.1f}" stroke="{xml_escape(box.color)}" stroke-width="0.7" stroke-dasharray="2,2"/>'
                )
            lines.append(
                f'  <text x="{lx:.1f}" y="{ly:.1f}" text-anchor="middle" font-family="sans-serif" font-size="9" font-weight="bold" fill="{xml_escape(box.color)}">{xml_escape(box.label)}</text>'
            )
        for tk_item in lin.enzyme_ticks:
            lines.append(
                f'  <line x1="{tk_item.x_inner:.1f}" y1="{tk_item.y_inner:.1f}" x2="{tk_item.x_outer:.1f}" y2="{tk_item.y_outer:.1f}" stroke="#8e24aa" stroke-width="1" stroke-dasharray="2,2"/>'
            )
            lines.append(
                f'  <text x="{tk_item.label_x:.1f}" y="{tk_item.label_y - 2:.1f}" text-anchor="middle" font-family="sans-serif" font-size="9" fill="#4a148c">{xml_escape(tk_item.label)}</text>'
            )

    # Optional Feature Table & Non-Cutting Enzymes block below the map
    if include_feature_table and (table_anns or non_cutters):
        y_cur = float(height) + 10.0
        lines.append(
            f'  <line x1="24" y1="{y_cur:.1f}" x2="{width - 24}" y2="{y_cur:.1f}" stroke="#cfd8dc" stroke-width="1"/>'
        )
        y_cur += 18.0
        seq_len = max(1, record.ungapped_length)
        if table_anns:
            lines.append(
                f'  <text x="28" y="{y_cur:.1f}" font-family="sans-serif" font-size="11" font-weight="bold" fill="#111111">Features ({len(table_anns)})</text>'
            )
            y_cur += 16.0
            # Header row
            lines.append(
                f'  <rect x="28" y="{y_cur - 12:.1f}" width="{width - 56}" height="16" fill="#eceff1"/>'
            )
            for cx_col, title in (
                (34, "Feature"),
                (260, "Category"),
                (440, "Strand"),
                (520, "Coordinates"),
                (760, "Length (bp)"),
            ):
                lines.append(
                    f'  <text x="{cx_col}" y="{y_cur:.1f}" font-family="sans-serif" font-size="9" font-weight="bold" fill="#37474f">{title}</text>'
                )
            y_cur += 18.0
            for ann in table_anns:
                coord_str, total_len = _format_feature_coords(ann, seq_len)
                lbl = ann.label or ann.name
                col = ann.color or "#1565c0"
                lines.append(
                    f'  <rect x="34" y="{y_cur - 8:.1f}" width="8" height="8" fill="{xml_escape(col)}"/>'
                )
                lines.append(
                    f'  <text x="46" y="{y_cur:.1f}" font-family="sans-serif" font-size="9" fill="#212121">{xml_escape(lbl)}</text>'
                )
                lines.append(
                    f'  <text x="260" y="{y_cur:.1f}" font-family="sans-serif" font-size="9" fill="#455a64">{xml_escape(ann.category or "")}</text>'
                )
                lines.append(
                    f'  <text x="440" y="{y_cur:.1f}" font-family="sans-serif" font-size="9" fill="#455a64">{xml_escape(ann.strand or ".")}</text>'
                )
                lines.append(
                    f'  <text x="520" y="{y_cur:.1f}" font-family="monospace" font-size="9" fill="#212121">{xml_escape(coord_str)}</text>'
                )
                lines.append(
                    f'  <text x="760" y="{y_cur:.1f}" font-family="monospace" font-size="9" fill="#212121">{total_len}</text>'
                )
                y_cur += 18.0
            y_cur += 8.0

        if non_cutters:
            lines.append(
                f'  <text x="28" y="{y_cur:.1f}" font-family="sans-serif" font-size="11" font-weight="bold" fill="#111111">Non-Cutting Enzymes (0 cuts): {len(non_cutters)}</text>'
            )
            y_cur += 16.0
            cur_line = ""
            for enz_name in non_cutters:
                nxt = f"{cur_line}, {enz_name}" if cur_line else enz_name
                if len(nxt) > 85 and cur_line:
                    lines.append(
                        f'  <text x="34" y="{y_cur:.1f}" font-family="sans-serif" font-size="9" fill="#546e7a">{xml_escape(cur_line)}</text>'
                    )
                    y_cur += 15.0
                    cur_line = enz_name
                else:
                    cur_line = nxt
            if cur_line:
                lines.append(
                    f'  <text x="34" y="{y_cur:.1f}" font-family="sans-serif" font-size="9" fill="#546e7a">{xml_escape(cur_line)}</text>'
                )

    lines.append("</svg>")
    return "\n".join(lines) + "\n"
