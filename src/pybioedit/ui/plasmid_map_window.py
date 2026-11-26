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


from ..io.plasmid_export import (
    _arc_polygon_points,
    _deg_to_xy,
    _linear_box_polygon_points,
    render_plasmid_map_svg,
)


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
