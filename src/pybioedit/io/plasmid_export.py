"""Toolkit-agnostic vector SVG renderer for circular and linear plasmid/feature maps."""

from __future__ import annotations

import math
from typing import Literal
from xml.sax.saxutils import escape as xml_escape

from ..models import (
    CircularMapLayout,
    LinearMapLayout,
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


def render_plasmid_map_svg(
    record: SequenceRecord,
    map_mode: Literal["circular", "linear"] = "circular",
    width: int = 920,
    height: int = 660,
    cutter_mode: Literal["unique", "dual", "all"] = "unique",
    overhang_filter: Literal["all", "5'", "3'", "blunt"] = "all",
    include_methylation_blocked: bool = False,
    show_enzymes: bool = True,
) -> str:
    sites = (
        filter_restriction_sites(
            record,
            cutter_mode=cutter_mode,
            overhang_filter=overhang_filter,
            include_methylation_blocked=include_methylation_blocked,
        )
        if show_enzymes
        else []
    )
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        f'  <rect x="0" y="0" width="{width}" height="{height}" fill="#ffffff"/>',
    ]

    if map_mode == "circular":
        layout: CircularMapLayout = build_circular_map_layout(
            record, width=float(width), height=float(height), sites=sites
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
            anchor_svg = "start" if feat.label_anchor == "w" else "end"
            lines.append(
                f'  <text x="{feat.label_x:.1f}" y="{feat.label_y + 3:.1f}" text-anchor="{anchor_svg}" font-family="sans-serif" font-size="10" font-weight="bold" fill="{xml_escape(feat.color)}">{xml_escape(feat.label)}</text>'
            )

        for tk_item in layout.enzyme_ticks:
            lines.append(
                f'  <line x1="{tk_item.x_inner:.1f}" y1="{tk_item.y_inner:.1f}" x2="{tk_item.x_outer:.1f}" y2="{tk_item.y_outer:.1f}" stroke="#8e24aa" stroke-width="1" stroke-dasharray="2,2"/>'
            )
            lines.append(
                f'  <line x1="{tk_item.x_outer:.1f}" y1="{tk_item.y_outer:.1f}" x2="{tk_item.label_x:.1f}" y2="{tk_item.label_y:.1f}" stroke="#8e24aa" stroke-width="0.8"/>'
            )
            anchor_svg = "start" if tk_item.label_anchor == "w" else "end"
            lines.append(
                f'  <text x="{tk_item.label_x:.1f}" y="{tk_item.label_y + 3:.1f}" text-anchor="{anchor_svg}" font-family="sans-serif" font-size="9" fill="#4a148c">{xml_escape(tk_item.label)}</text>'
            )
    else:
        lin: LinearMapLayout = build_linear_map_layout(
            record, width=float(width), height=float(height), sites=sites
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
            lines.append(
                f'  <text x="{(box.x0 + box.x1) / 2.0:.1f}" y="{box.y0 - 3:.1f}" text-anchor="middle" font-family="sans-serif" font-size="9" font-weight="bold" fill="{xml_escape(box.color)}">{xml_escape(box.label)}</text>'
            )
        for tk_item in lin.enzyme_ticks:
            lines.append(
                f'  <line x1="{tk_item.x_inner:.1f}" y1="{tk_item.y_inner:.1f}" x2="{tk_item.x_outer:.1f}" y2="{tk_item.y_outer:.1f}" stroke="#8e24aa" stroke-width="1" stroke-dasharray="2,2"/>'
            )
            lines.append(
                f'  <text x="{tk_item.label_x:.1f}" y="{tk_item.label_y - 2:.1f}" text-anchor="middle" font-family="sans-serif" font-size="9" fill="#4a148c">{xml_escape(tk_item.label)}</text>'
            )

    lines.append("</svg>")
    return "\n".join(lines) + "\n"
