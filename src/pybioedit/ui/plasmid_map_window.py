"""Interactive Circular & Linear Plasmid / Feature Map Window with Vector SVG Export."""

from __future__ import annotations

import math
import tkinter as tk
from tkinter import filedialog, ttk
from typing import Callable, Literal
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


class PlasmidMapWindow(tk.Toplevel):
    """Interactive Circular & Linear Vector/Feature Schematic Viewer."""

    def __init__(
        self,
        parent: tk.Misc,
        record: SequenceRecord,
        on_jump_to_position: Callable[[int], None] | None = None,
    ):
        super().__init__(parent)
        self.record = record
        self.on_jump_to_position = on_jump_to_position

        self.title(f"PyBioEdit — Plasmid & Feature Map: {record.name}")
        self.geometry("980x720")
        self.minsize(740, 520)

        default_mode = "circular" if record.is_circular else "linear"
        self.map_mode_var = tk.StringVar(value=default_mode)
        self.cutter_mode_var = tk.StringVar(value="unique")
        self.overhang_var = tk.StringVar(value="all")
        self.show_enzymes_var = tk.BooleanVar(value=True)
        self.show_blocked_var = tk.BooleanVar(value=False)

        self._hit_regions: list[tuple[float, float, float, float, str, int]] = []
        self._hover_tip: tuple[float, float, str] | None = None

        self._build_toolbar()
        self._build_canvas()
        self.bind("<Escape>", lambda _e: self.destroy())
        self.redraw()

    def _build_toolbar(self) -> None:
        tb = ttk.Frame(self, padding=(8, 6))
        tb.pack(side=tk.TOP, fill=tk.X)

        ttk.Label(tb, text="View:").pack(side=tk.LEFT, padx=(0, 4))
        ttk.Radiobutton(
            tb,
            text="Circular",
            variable=self.map_mode_var,
            value="circular",
            command=self.redraw,
        ).pack(side=tk.LEFT, padx=2)
        ttk.Radiobutton(
            tb,
            text="Linear",
            variable=self.map_mode_var,
            value="linear",
            command=self.redraw,
        ).pack(side=tk.LEFT, padx=(2, 8))

        ttk.Separator(tb, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=6)

        ttk.Checkbutton(
            tb,
            text="Restriction Sites:",
            variable=self.show_enzymes_var,
            command=self.redraw,
        ).pack(side=tk.LEFT, padx=(0, 4))

        cutter_cb = ttk.Combobox(
            tb,
            textvariable=self.cutter_mode_var,
            values=["unique", "dual", "all"],
            width=8,
            state="readonly",
        )
        cutter_cb.pack(side=tk.LEFT, padx=(0, 6))
        cutter_cb.bind("<<ComboboxSelected>>", lambda _e: self.redraw())

        ttk.Label(tb, text="Overhang:").pack(side=tk.LEFT, padx=(0, 4))
        ovh_cb = ttk.Combobox(
            tb,
            textvariable=self.overhang_var,
            values=["all", "5'", "3'", "blunt"],
            width=7,
            state="readonly",
        )
        ovh_cb.pack(side=tk.LEFT, padx=(0, 6))
        ovh_cb.bind("<<ComboboxSelected>>", lambda _e: self.redraw())

        ttk.Checkbutton(
            tb,
            text="Include Dam/Dcm Blocked",
            variable=self.show_blocked_var,
            command=self.redraw,
        ).pack(side=tk.LEFT, padx=(4, 8))

        ttk.Button(tb, text="Export SVG...", width=13, command=self.export_svg).pack(
            side=tk.RIGHT, padx=2
        )

    def _build_canvas(self) -> None:
        self.canvas = tk.Canvas(self, bg="#ffffff", highlightthickness=0)
        self.canvas.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.canvas.bind("<Configure>", lambda _e: self.redraw())
        self.canvas.bind("<Motion>", self._on_mouse_move)
        self.canvas.bind("<Leave>", self._on_mouse_leave)
        self.canvas.bind("<Button-1>", self._on_mouse_click)

        self.status_var = tk.StringVar(value="Ready")
        ttk.Label(
            self,
            textvariable=self.status_var,
            relief=tk.SUNKEN,
            anchor=tk.W,
            padding=(8, 3),
        ).pack(side=tk.BOTTOM, fill=tk.X)

    def _filtered_sites(self) -> list[RestrictionSite]:
        if not self.show_enzymes_var.get():
            return []
        return filter_restriction_sites(
            self.record,
            cutter_mode=self.cutter_mode_var.get(),  # type: ignore[arg-type]
            overhang_filter=self.overhang_var.get(),  # type: ignore[arg-type]
            include_methylation_blocked=self.show_blocked_var.get(),
        )

    def redraw(self) -> None:
        self.canvas.delete("all")
        self._hit_regions.clear()

        cw = max(400, self.canvas.winfo_width())
        ch = max(320, self.canvas.winfo_height())
        sites = self._filtered_sites()
        mode = self.map_mode_var.get()

        if mode == "circular":
            layout = build_circular_map_layout(
                self.record, width=float(cw), height=float(ch), sites=sites
            )
            self._draw_circular(layout)
        else:
            layout = build_linear_map_layout(
                self.record, width=float(cw), height=float(ch), sites=sites
            )
            self._draw_linear(layout)

        if self._hover_tip is not None:
            hx, hy, tip_text = self._hover_tip
            est_w = len(tip_text) * 6 + 14
            est_h = 20
            tx0 = min(max(6.0, hx + 12.0), max(6.0, cw - est_w - 6.0))
            ty0 = min(max(6.0, hy + 14.0), max(6.0, ch - est_h - 6.0))
            self.canvas.create_rectangle(
                tx0, ty0, tx0 + est_w, ty0 + est_h, fill="#fffde7", outline="#616161"
            )
            self.canvas.create_text(
                tx0 + 6.0,
                ty0 + est_h / 2.0,
                anchor=tk.W,
                text=tip_text,
                font=("TkDefaultFont", 8),
                fill="#212121",
            )

        self.status_var.set(
            f"{self.record.name} | {self.record.ungapped_length} bp ({self.record.topology}) | "
            f"Features: {len(self.record.annotations)} | Restriction sites shown: {len(sites)} "
            f"(Click any feature or cut site to jump to sequence)"
        )

    def _draw_circular(self, layout: CircularMapLayout) -> None:
        cx, cy, r_bb = layout.center_x, layout.center_y, layout.backbone_radius
        self.canvas.create_oval(
            cx - r_bb, cy - r_bb, cx + r_bb, cy + r_bb, outline="#37474f", width=2.2
        )
        self.canvas.create_text(
            cx, cy - 9, text=layout.title, font=("TkDefaultFont", 12, "bold"), fill="#111111"
        )
        self.canvas.create_text(
            cx,
            cy + 11,
            text=f"{layout.seq_length} bp ({self.record.topology})",
            font=("TkDefaultFont", 9),
            fill="#546e7a",
        )

        for bp, rx0, ry0, rx1, ry1, deg in layout.ruler_ticks:
            self.canvas.create_line(rx0, ry0, rx1, ry1, fill="#607d8b", width=1)
            tx, ty = _deg_to_xy(cx, cy, r_bb - 15.0, deg)
            self.canvas.create_text(
                tx, ty, text=str(bp), font=("TkDefaultFont", 7), fill="#455a64"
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
                self.canvas.create_polygon(pts, fill=feat.color, outline="#212121", width=0.8)

            anchor = tk.W if feat.label_anchor == "w" else tk.E
            self.canvas.create_text(
                feat.label_x,
                feat.label_y,
                anchor=anchor,
                text=feat.label,
                font=("TkDefaultFont", 9, "bold"),
                fill=feat.color,
            )
            lbl_w = max(40.0, len(feat.label) * 6.5)
            lx0 = feat.label_x if anchor == tk.W else feat.label_x - lbl_w
            tip = (
                f"{feat.name} [{feat.category or 'feature'}] "
                f"({feat.start_bp}..{feat.end_bp}, {feat.strand or 'unstranded'})"
            )
            self._hit_regions.append(
                (lx0, feat.label_y - 8.0, lx0 + lbl_w, feat.label_y + 8.0, tip, feat.start_bp)
            )

        for tk_item in layout.enzyme_ticks:
            self.canvas.create_line(
                tk_item.x_inner,
                tk_item.y_inner,
                tk_item.x_outer,
                tk_item.y_outer,
                fill="#8e24aa",
                width=1,
                dash=(2, 2),
            )
            self.canvas.create_line(
                tk_item.x_outer,
                tk_item.y_outer,
                tk_item.label_x,
                tk_item.label_y,
                fill="#8e24aa",
                width=0.9,
            )
            anchor = tk.W if tk_item.label_anchor == "w" else tk.E
            self.canvas.create_text(
                tk_item.label_x,
                tk_item.label_y,
                anchor=anchor,
                text=tk_item.label,
                font=("TkDefaultFont", 8),
                fill="#4a148c",
            )
            lbl_w = max(44.0, len(tk_item.label) * 6.0)
            lx0 = tk_item.label_x if anchor == tk.W else tk_item.label_x - lbl_w
            st = tk_item.site
            tip = (
                f"{st.enzyme} ({st.recognition_seq}) — Cut top: {st.cut_top}, "
                f"bottom: {st.cut_bottom} ({st.overhang} overhang)"
            )
            self._hit_regions.append(
                (lx0, tk_item.label_y - 7.0, lx0 + lbl_w, tk_item.label_y + 7.0, tip, st.cut_top)
            )

    def _draw_linear(self, layout: LinearMapLayout) -> None:
        self.canvas.create_text(
            layout.x_start,
            24,
            anchor=tk.W,
            text=f"{layout.title} ({layout.seq_length} bp, {self.record.topology})",
            font=("TkDefaultFont", 12, "bold"),
            fill="#111111",
        )
        self.canvas.create_line(
            layout.x_start,
            layout.backbone_y,
            layout.x_end,
            layout.backbone_y,
            fill="#37474f",
            width=2.5,
        )
        for bp, rx, ry0, ry1 in layout.ruler_ticks:
            self.canvas.create_line(rx, ry0, rx, ry1, fill="#546e7a", width=1)
            self.canvas.create_text(
                rx, ry1 + 11, text=str(bp), font=("TkDefaultFont", 8), fill="#455a64"
            )

        for box in layout.features:
            n_segs = len(box.segment_boxes)
            if n_segs > 1:
                mid_y = (box.y0 + box.y1) / 2.0
                self.canvas.create_line(
                    box.x0, mid_y, box.x1, mid_y, fill=box.color, width=1.5, dash=(3, 2)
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
                self.canvas.create_polygon(pts, fill=box.color, outline="#212121", width=0.8)

            self.canvas.create_text(
                (box.x0 + box.x1) / 2.0,
                box.y0 - 6.0,
                text=box.label,
                font=("TkDefaultFont", 8, "bold"),
                fill=box.color,
            )
            tip = (
                f"{box.name} [{box.category or 'feature'}] "
                f"({box.start_bp}..{box.end_bp}, {box.strand or 'unstranded'})"
            )
            self._hit_regions.append((box.x0, box.y0 - 12.0, box.x1, box.y1, tip, box.start_bp))

        for tk_item in layout.enzyme_ticks:
            self.canvas.create_line(
                tk_item.x_inner,
                tk_item.y_inner,
                tk_item.x_outer,
                tk_item.y_outer,
                fill="#8e24aa",
                width=1,
                dash=(2, 2),
            )
            self.canvas.create_text(
                tk_item.label_x,
                tk_item.label_y - 4.0,
                text=tk_item.label,
                font=("TkDefaultFont", 8),
                fill="#4a148c",
            )
            lbl_w = max(44.0, len(tk_item.label) * 6.0)
            st = tk_item.site
            tip = (
                f"{st.enzyme} ({st.recognition_seq}) — Cut top: {st.cut_top}, "
                f"bottom: {st.cut_bottom} ({st.overhang} overhang)"
            )
            self._hit_regions.append(
                (
                    tk_item.label_x - lbl_w / 2.0,
                    tk_item.label_y - 12.0,
                    tk_item.label_x + lbl_w / 2.0,
                    tk_item.label_y + 4.0,
                    tip,
                    st.cut_top,
                )
            )

    def _hit_test(self, x: float, y: float) -> tuple[str, int] | None:
        for x0, y0, x1, y1, tip, bp_pos in reversed(self._hit_regions):
            if x0 <= x <= x1 and y0 <= y <= y1:
                return (tip, bp_pos)
        return None

    def _on_mouse_leave(self, _event) -> None:
        if self._hover_tip is not None:
            self._hover_tip = None
            self.canvas.configure(cursor="")
            self.redraw()

    def _on_mouse_move(self, event) -> None:
        hit = self._hit_test(float(event.x), float(event.y))
        new_tip = (float(event.x), float(event.y), hit[0]) if hit is not None else None
        self.canvas.configure(cursor="hand2" if hit is not None else "")
        if new_tip != self._hover_tip:
            self._hover_tip = new_tip
            self.redraw()

    def _on_mouse_click(self, event) -> None:
        hit = self._hit_test(float(event.x), float(event.y))
        if hit is not None and self.on_jump_to_position is not None:
            self.on_jump_to_position(hit[1])

    def export_svg(self) -> None:
        path = filedialog.asksaveasfilename(
            title="Export Plasmid / Feature Map SVG",
            defaultextension=".svg",
            initialfile=f"{self.record.name}_map.svg",
            filetypes=[("SVG Vector Figure", "*.svg")],
            parent=self,
        )
        if not path:
            return
        svg_text = render_plasmid_map_svg(
            self.record,
            map_mode=self.map_mode_var.get(),  # type: ignore[arg-type]
            width=max(720, self.canvas.winfo_width()),
            height=max(520, self.canvas.winfo_height()),
            cutter_mode=self.cutter_mode_var.get(),  # type: ignore[arg-type]
            overhang_filter=self.overhang_var.get(),  # type: ignore[arg-type]
            include_methylation_blocked=self.show_blocked_var.get(),
            show_enzymes=self.show_enzymes_var.get(),
        )
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(svg_text)
        self.status_var.set(f"Exported map SVG: {path}")
