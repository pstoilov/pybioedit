"""Interactive preview & print/graphical export window (SVG, PDF, PNG) for annotated sequences."""

from __future__ import annotations

import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from ..constants import AA_COLORS, NUC_COLORS
from ..io.sequence_export import (
    _contrast_text_hex,
    _compute_page_bands_scene_units,
    _build_sequence_scene,
    compute_page_count,
    PAGE_PRESETS_PT,
    PageSetup,
    SequenceGraphicOptions,
    _normalize_hex,
    _pack_line_lanes,
    _unit_to_pt,
    _visible_annotations,
    compute_box_residues_per_line,
    export_annotated_sequence_graphic,
)
from ..models import SequenceRecord


class FeatureVisibilityDialog(tk.Toplevel):
    """Non-destructive checklist dialog controlling which features are shown in the print preview."""

    def __init__(
        self,
        parent: tk.Misc,
        record: SequenceRecord,
        hidden_indices: set[int],
        on_change,
    ):
        super().__init__(parent)
        self.title(f"PyBioEdit — Display Features: {record.name}")
        self.geometry("540x360")
        self.transient(parent)
        self._on_change = on_change
        self._vars: list[tuple[int, tk.BooleanVar]] = []

        cols = ("Visible", "Label", "Name", "Category", "Strand", "Span")
        tree = ttk.Treeview(self, columns=cols, show="headings", selectmode="browse")
        widths = (70, 110, 120, 95, 60, 85)
        for col, w in zip(cols, widths):
            tree.heading(col, text=col)
            tree.column(col, width=w, anchor=tk.W)
        tree.pack(side=tk.TOP, fill=tk.BOTH, expand=True, padx=10, pady=(10, 6))

        for idx, ann in enumerate(record.annotations):
            is_vis = idx not in hidden_indices
            var = tk.BooleanVar(value=is_vis)
            self._vars.append((idx, var))
            tree.insert(
                "",
                tk.END,
                iid=str(idx),
                values=(
                    "Yes" if is_vis else "Hidden",
                    ann.label,
                    ann.name,
                    ann.category,
                    ann.strand or ".",
                    f"{ann.start}..{ann.end}",
                ),
            )

        def _toggle_iid(iid: str) -> None:
            try:
                idx = int(iid)
            except ValueError:
                return
            for a_idx, v in self._vars:
                if a_idx == idx:
                    v.set(not v.get())
                    tree.set(iid, "Visible", "Yes" if v.get() else "Hidden")
                    break
            self._emit_hidden()

        def _set_all(vis: bool) -> None:
            for a_idx, v in self._vars:
                v.set(vis)
                tree.set(str(a_idx), "Visible", "Yes" if vis else "Hidden")
            self._emit_hidden()

        tree.bind("<Double-1>", lambda _e: _toggle_iid(tree.focus()) if tree.focus() else None)
        tree.bind("<space>", lambda _e: _toggle_iid(tree.focus()) if tree.focus() else None)

        btns = ttk.Frame(self, padding=(10, 6))
        btns.pack(side=tk.BOTTOM, fill=tk.X)
        ttk.Button(
            btns, text="Toggle Selected",
            command=lambda: _toggle_iid(tree.focus()) if tree.focus() else None,
        ).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Button(btns, text="Show All", command=lambda: _set_all(True)).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Button(btns, text="Hide All", command=lambda: _set_all(False)).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Button(btns, text="Close", command=self.destroy).pack(side=tk.RIGHT)

    def _emit_hidden(self) -> None:
        hidden = {a_idx for a_idx, v in self._vars if not v.get()}
        if callable(self._on_change):
            self._on_change(hidden)


class SequencePrintExportWindow(tk.Toplevel):
    """Preview window for framing an annotated sequence, toggling feature visibility, and exporting SVG/PDF/PNG."""

    BLOCK_SIZE = 10

    def __init__(self, parent: tk.Misc, record: SequenceRecord, is_protein: bool = False):
        super().__init__(parent)
        self.record = record
        self.is_protein = bool(is_protein or record.is_toggled_protein)

        self.title(f"PyBioEdit — Print / Graphical Export: {record.name}")
        self.geometry("1020x700")
        self.minsize(760, 500)

        self.hidden_indices: set[int] = set()
        self.view_zoom: float = 1.0       # Preview viewport zoom only
        self.size_scale: float = 1.0      # Font, base cell, and feature track size

        self.preset_var = tk.StringVar(value="US Letter")
        self.orientation_var = tk.StringVar(value="portrait")
        self.custom_w_var = tk.StringVar(value="8.5")
        self.custom_h_var = tk.StringVar(value="11.0")
        self.custom_unit_var = tk.StringVar(value="in")
        self.box_w_var = tk.StringVar(value="7.5")
        self.box_h_var = tk.StringVar(value="10.0")
        self.dpi_var = tk.StringVar(value="150")
        self.multipage_var = tk.BooleanVar(value=True)

        self._build_controls()
        self._build_canvas()
        self.bind("<Escape>", lambda _e: self.destroy())
        self.redraw()

    def _build_controls(self) -> None:
        top = ttk.Frame(self, padding=(8, 6))
        top.pack(side=tk.TOP, fill=tk.X)

        ttk.Button(top, text="Features...", command=self.open_feature_visibility_dialog).pack(
            side=tk.LEFT, padx=(0, 8)
        )

        ttk.Label(top, text="Page:").pack(side=tk.LEFT, padx=(0, 2))
        preset_cb = ttk.Combobox(
            top,
            textvariable=self.preset_var,
            values=list(PAGE_PRESETS_PT.keys()) + ["Custom"],
            width=9,
            state="readonly",
        )
        preset_cb.pack(side=tk.LEFT, padx=(0, 6))
        preset_cb.bind("<<ComboboxSelected>>", lambda _e: self.redraw())

        ttk.Label(top, text="Orient:").pack(side=tk.LEFT, padx=(0, 2))
        ori_cb = ttk.Combobox(
            top,
            textvariable=self.orientation_var,
            values=["portrait", "landscape"],
            width=9,
            state="readonly",
        )
        ori_cb.pack(side=tk.LEFT, padx=(0, 6))
        ori_cb.bind("<<ComboboxSelected>>", lambda _e: self.redraw())

        ttk.Label(top, text="Page W/H:").pack(side=tk.LEFT)
        ttk.Entry(top, textvariable=self.custom_w_var, width=5).pack(side=tk.LEFT, padx=(2, 2))
        ttk.Entry(top, textvariable=self.custom_h_var, width=5).pack(side=tk.LEFT, padx=(0, 2))
        unit_cb = ttk.Combobox(
            top,
            textvariable=self.custom_unit_var,
            values=["in", "mm", "pt"],
            width=4,
            state="readonly",
        )
        unit_cb.pack(side=tk.LEFT, padx=(0, 6))
        unit_cb.bind("<<ComboboxSelected>>", lambda _e: self.redraw())

        ttk.Label(top, text="Box W/H:").pack(side=tk.LEFT)
        ttk.Entry(top, textvariable=self.box_w_var, width=5).pack(side=tk.LEFT, padx=(2, 2))
        ttk.Entry(top, textvariable=self.box_h_var, width=5).pack(side=tk.LEFT, padx=(0, 4))
        ttk.Button(top, text="Apply", width=6, command=self.redraw).pack(side=tk.LEFT, padx=(0, 6))

        ttk.Button(top, text="Export Graphic...", command=self.export_graphic).pack(
            side=tk.RIGHT, padx=(6, 0)
        )
        ttk.Button(top, text="Zoom -", width=7, command=lambda: self.adjust_zoom(-0.15)).pack(
            side=tk.RIGHT, padx=2
        )
        ttk.Button(top, text="Zoom +", width=7, command=lambda: self.adjust_zoom(0.15)).pack(
            side=tk.RIGHT, padx=2
        )
        ttk.Button(top, text="Size -", width=7, command=lambda: self.adjust_size(-0.15)).pack(
            side=tk.RIGHT, padx=2
        )
        ttk.Button(top, text="Size +", width=7, command=lambda: self.adjust_size(0.15)).pack(
            side=tk.RIGHT, padx=2
        )

    def _build_canvas(self) -> None:
        wrap = ttk.Frame(self)
        wrap.pack(side=tk.TOP, fill=tk.BOTH, expand=True)
        self.canvas = tk.Canvas(wrap, bg="#eef2f5", highlightthickness=0)
        self.vbar = ttk.Scrollbar(wrap, orient=tk.VERTICAL, command=self.canvas.yview)
        self.canvas.configure(yscrollcommand=self.vbar.set)
        self.canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.vbar.pack(side=tk.RIGHT, fill=tk.Y)

        self.canvas.bind("<Configure>", lambda _e: self.redraw())
        self.status_var = tk.StringVar(value="Ready")
        ttk.Label(
            self, textvariable=self.status_var, relief=tk.SUNKEN, anchor=tk.W, padding=(8, 3)
        ).pack(side=tk.BOTTOM, fill=tk.X)

    def adjust_zoom(self, delta: float) -> None:
        """Magnify or shrink the on-screen preview viewport without changing font/feature size."""
        self.view_zoom = max(0.5, min(2.5, round(self.view_zoom + delta, 2)))
        self.redraw()

    def adjust_size(self, delta: float) -> None:
        """Change font, nucleotide block, and feature track size."""
        self.size_scale = max(0.6, min(2.0, round(self.size_scale + delta, 2)))
        self.redraw()

    def open_feature_visibility_dialog(self) -> FeatureVisibilityDialog:
        def _apply_hidden(new_hidden: set[int]) -> None:
            self.hidden_indices = set(new_hidden)
            self.redraw()

        return FeatureVisibilityDialog(self, self.record, self.hidden_indices, _apply_hidden)

    def _parse_float(self, var: tk.StringVar, default: float) -> float:
        try:
            return float(var.get().strip())
        except (ValueError, AttributeError):
            return default

    def build_page_setup(self) -> PageSetup:
        cw = self._parse_float(self.custom_w_var, 8.5)
        ch = self._parse_float(self.custom_h_var, 11.0)
        bw = self._parse_float(self.box_w_var, 7.5)
        bh = self._parse_float(self.box_h_var, 10.0)
        try:
            dpi = int(float(self.dpi_var.get().strip() or "150"))
        except ValueError:
            dpi = 150
        unit: str = self.custom_unit_var.get()  # type: ignore[assignment]
        return PageSetup(
            preset=self.preset_var.get(),  # type: ignore[arg-type]
            orientation=self.orientation_var.get(),  # type: ignore[arg-type]
            custom_width=cw,
            custom_height=ch,
            custom_unit=unit,  # type: ignore[arg-type]
            dpi=dpi,
            fit_to_page=not bool(self.multipage_var.get()),
            box_width=bw,
            box_height=bh,
            box_unit=unit,  # type: ignore[arg-type]
        )

    def _effective_residues_per_line(self, page: PageSetup | None = None) -> int:
        pg = page or self.build_page_setup()
        box_w_pt, _box_h_pt = pg.sequence_box_pt()
        s = self.size_scale
        return compute_box_residues_per_line(
            box_width_pt=box_w_pt,
            char_w=11.0 * s,
            block_size=self.BLOCK_SIZE,
            block_gap=10.0 * s,
            coord_pad_pt=84.0 * s,
        )

    def build_graphic_options(self) -> SequenceGraphicOptions:
        pg = self.build_page_setup()
        return SequenceGraphicOptions(
            residues_per_line=self._effective_residues_per_line(pg),
            block_size=self.BLOCK_SIZE,
            size_scale=self.size_scale,
            hidden_annotation_indices=set(self.hidden_indices),
            is_protein=self.is_protein,
            show_header=True,
        )

    def redraw(self) -> None:
        self.canvas.delete("all")
        page = self.build_page_setup()
        opts = self.build_graphic_options()
        m = opts.scaled_metrics()

        pw_pt, ph_pt = page.page_size_pt()
        box_w_pt, box_h_pt = page.sequence_box_pt()
        margin_pt = max(0.0, float(page.margin_pt))

        cw = max(420, self.canvas.winfo_width())
        base_sheet_scale = max(0.42, min(1.35, (cw - 56.0) / max(1.0, pw_pt)))
        px_per_pt = base_sheet_scale * self.view_zoom

        sheet_w = pw_pt * px_per_pt
        sheet_h = ph_pt * px_per_pt
        x0_sheet = max(18.0, (cw - sheet_w) / 2.0)
        y0_sheet = 18.0

        scene = _build_sequence_scene(self.record, opts)
        bands = _compute_page_bands_scene_units(scene, page)
        num_pages = len(bands)
        rpl = opts.residues_per_line
        vis_anns = _visible_annotations(self.record, self.hidden_indices)

        page_gap_px = 18.0 * px_per_pt
        for p_i, (y_band_start, band_h_scene, sc) in enumerate(bands):
            py0 = y0_sheet + p_i * (sheet_h + page_gap_px)
            self.canvas.create_rectangle(
                x0_sheet, py0, x0_sheet + sheet_w, py0 + sheet_h,
                fill="#ffffff", outline="#607d8b", width=1.5
            )
            bx0_p = x0_sheet + margin_pt * px_per_pt
            by0_p = py0 + margin_pt * px_per_pt
            bw_p = box_w_pt * px_per_pt
            bh_p = box_h_pt * px_per_pt
            self.canvas.create_rectangle(
                bx0_p, by0_p, bx0_p + bw_p, by0_p + bh_p,
                fill="", outline="#90a4ae", dash=(4, 3)
            )
            if num_pages > 1:
                self.canvas.create_text(
                    x0_sheet + sheet_w - 8.0, py0 + sheet_h - 8.0,
                    anchor=tk.SE, text=f"Page {p_i + 1}/{num_pages}",
                    font=("TkDefaultFont", 8), fill="#607d8b"
                )

            draw_s = sc * px_per_pt
            y_band_end = y_band_start + band_h_scene

            def map_pt(sx: float, sy: float) -> tuple[float, float]:
                return (bx0_p + sx * draw_s, by0_p + (sy - y_band_start) * draw_s)

            for x, y, w, h, fill, stroke, sw in scene.rects:
                if (y + h) < y_band_start - 2.0 or y > y_band_end + 2.0:
                    continue
                x0, y0 = map_pt(x, y)
                self.canvas.create_rectangle(
                    x0, y0, x0 + w * draw_s, y0 + h * draw_s,
                    fill=fill, outline=stroke, width=max(0.5, sw * draw_s)
                )

            for pts, fill, stroke, sw in scene.polygons:
                ys = [py for _px, py in pts]
                if max(ys) < y_band_start - 2.0 or min(ys) > y_band_end + 2.0:
                    continue
                flat: list[float] = []
                for px, py in pts:
                    mx_c, my_c = map_pt(px, py)
                    flat.extend([mx_c, my_c])
                if len(flat) >= 6:
                    self.canvas.create_polygon(
                        flat, fill=fill, outline=stroke, width=max(0.5, sw * draw_s)
                    )

            for x0, y0, x1, y1, stroke, sw, dashed in scene.lines:
                if max(y0, y1) < y_band_start - 2.0 or min(y0, y1) > y_band_end + 2.0:
                    continue
                mx0, my0 = map_pt(x0, y0)
                mx1, my1 = map_pt(x1, y1)
                self.canvas.create_line(
                    mx0, my0, mx1, my1,
                    fill=stroke, width=max(1.0, sw * draw_s),
                    dash=(3, 2) if dashed else ()
                )

            for x, y, txt, fsz, color, anchor, bold in scene.texts:
                if y < y_band_start - 4.0 or y > y_band_end + 4.0:
                    continue
                mx_t, my_t = map_pt(x, y)
                eff_fsz = max(6, min(18, int(round(fsz * draw_s))))
                tk_anc = {"start": tk.W, "middle": tk.CENTER, "end": tk.E}.get(anchor, tk.W)
                font_fam = "Courier New" if bold else "TkDefaultFont"
                self.canvas.create_text(
                    mx_t, my_t - eff_fsz * 0.35,
                    anchor=tk_anc, text=txt,
                    font=(font_fam, eff_fsz, "bold" if bold else "normal"),
                    fill=color
                )

        total_pages_h = num_pages * (sheet_h + page_gap_px) + 24.0
        self.canvas.configure(scrollregion=(0, 0, max(cw, x0_sheet + sheet_w + 24), total_pages_h))
        self.status_var.set(
            f"{self.record.name} | {page.preset} ({page.orientation}) | Pages: {num_pages} | "
            f"Zoom: {int(self.view_zoom * 100)}% | Size: {int(self.size_scale * 100)}% | "
            f"Box wrap: {rpl} nt | Features shown: {len(vis_anns)}/{len(self.record.annotations)}"
        )

    def export_graphic(self) -> None:
        path = filedialog.asksaveasfilename(
            title="Export Annotated Sequence Graphic",
            defaultextension=".svg",
            initialfile=f"{self.record.name}_annotated.svg",
            filetypes=[
                ("SVG Vector Image (*.svg)", "*.svg"),
                ("PDF Document (*.pdf)", "*.pdf"),
                ("PNG Image (*.png)", "*.png"),
            ],
            parent=self,
        )
        if not path:
            return
        try:
            out_path = export_annotated_sequence_graphic(
                path,
                self.record,
                options=self.build_graphic_options(),
                page=self.build_page_setup(),
            )
            self.status_var.set(f"Exported graphic: {out_path}")
        except Exception as exc:
            messagebox.showerror("Export Failed", str(exc), parent=self)
