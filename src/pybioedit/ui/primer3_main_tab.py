"""Read-only sequence region selector & Primer3Plus 'Main' tab widget."""

from __future__ import annotations

import tkinter as tk
from tkinter import messagebox, ttk

from ..constants import NUC_COLORS
from ..models import SequenceRecord
from ..tools.primer3_config import Primer3Config, sanitize_dna_seq


class ReadOnlySequenceSelector(ttk.Frame):
    """Non-editable sequence view (10-nt blocks, 50 nt/line, ruler, annotations) supporting range selection."""

    BLOCK_SIZE = 10
    BLOCKS_PER_LINE = 5
    RESIDUES_PER_LINE = BLOCK_SIZE * BLOCKS_PER_LINE

    def __init__(self, parent: tk.Misc, record: SequenceRecord, height: int = 210):
        super().__init__(parent)
        self.record = record
        self.seq_chars: list[str] = list(sanitize_dna_seq(record.ungapped_sequence_str))
        self.selection: tuple[int, int] | None = None
        self._drag_anchor: int | None = None

        self.target_spans: list[tuple[int, int]] = []
        self.excluded_spans: list[tuple[int, int]] = []
        self.included_spans: list[tuple[int, int]] = []

        self.char_w = 12
        self.seq_h = 20
        self.block_gap = 10
        self.left_margin = 56
        self.right_margin = 56
        self.ruler_h = 22
        self.track_h = 16
        self.track_gap = 2
        self.line_bottom_pad = 12

        self._line_layouts: list[dict] = []

        self.canvas = tk.Canvas(
            self, bg="#ffffff", height=height, highlightthickness=1, highlightbackground="#cfd8dc"
        )
        self.vbar = ttk.Scrollbar(self, orient=tk.VERTICAL, command=self.canvas.yview)
        self.canvas.configure(yscrollcommand=self.vbar.set)
        self.canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.vbar.pack(side=tk.RIGHT, fill=tk.Y)

        self.canvas.bind("<Configure>", lambda _e: self.redraw())
        self.canvas.bind("<Button-1>", self._on_down)
        self.canvas.bind("<B1-Motion>", self._on_drag)
        self.canvas.bind("<ButtonRelease-1>", self._on_up)
        self.canvas.bind("<MouseWheel>", self._on_wheel)
        self.canvas.bind("<Button-4>", lambda _e: self.canvas.yview_scroll(-3, "units"))
        self.canvas.bind("<Button-5>", lambda _e: self.canvas.yview_scroll(3, "units"))
        self.redraw()

    def set_region_overlays(
        self,
        targets: list[tuple[int, int]],
        excluded: list[tuple[int, int]],
        included: list[tuple[int, int]],
    ) -> None:
        self.target_spans = list(targets)
        self.excluded_spans = list(excluded)
        self.included_spans = list(included)
        self.redraw()

    def get_selected_1based_range(self) -> tuple[int, int] | None:
        if self.selection is None or not self.seq_chars:
            return None
        s0, s1 = self.selection
        return (min(s0, s1) + 1, max(s0, s1) + 1)

    def _on_wheel(self, event) -> None:
        self.canvas.yview_scroll(-3 if event.delta > 0 else 3, "units")

    def _base_x_on_line(self, offset_in_line: int) -> float:
        block_idx = offset_in_line // self.BLOCK_SIZE
        return self.left_margin + offset_in_line * self.char_w + block_idx * self.block_gap

    def _canvas_xy_to_idx(self, cx: float, cy: float) -> int | None:
        if not self.seq_chars:
            return None
        for lay in self._line_layouts:
            if (lay["seq_y0"] - 4) <= cy <= (lay["seq_y1"] + 5):
                start_0 = lay["start_0"]
                end_0 = lay["end_0"]
                count = end_0 - start_0
                best_idx = start_0
                best_dist = float("inf")
                for off in range(count):
                    bx0 = self._base_x_on_line(off)
                    bx1 = bx0 + self.char_w
                    if bx0 <= cx <= bx1:
                        return start_0 + off
                    dist = abs(cx - ((bx0 + bx1) / 2.0))
                    if dist < best_dist:
                        best_dist = dist
                        best_idx = start_0 + off
                return best_idx
        return None

    def _on_down(self, event) -> None:
        cx = self.canvas.canvasx(event.x)
        cy = self.canvas.canvasy(event.y)
        idx = self._canvas_xy_to_idx(cx, cy)
        if idx is None:
            return
        if bool(event.state & 0x0001) and self.selection is not None:
            anchor = self.selection[0]
            self.selection = (min(anchor, idx), max(anchor, idx))
        else:
            self._drag_anchor = idx
            self.selection = (idx, idx)
        self.redraw()

    def _on_drag(self, event) -> None:
        if self._drag_anchor is None:
            return
        cx = self.canvas.canvasx(event.x)
        cy = self.canvas.canvasy(event.y)
        idx = self._canvas_xy_to_idx(cx, cy)
        if idx is not None:
            self.selection = (min(self._drag_anchor, idx), max(self._drag_anchor, idx))
            self.redraw()

    def _on_up(self, _event) -> None:
        self._drag_anchor = None

    def _pos_in_spans_1based(self, pos_1: int, spans: list[tuple[int, int]]) -> bool:
        return any(s <= pos_1 <= e for s, e in spans)

    def redraw(self) -> None:
        self.canvas.delete("all")
        self._line_layouts.clear()

        seq = self.seq_chars
        n = len(seq)
        total_lines = max(1, (n + self.RESIDUES_PER_LINE - 1) // self.RESIDUES_PER_LINE)
        content_w = (
            self.left_margin
            + self.RESIDUES_PER_LINE * self.char_w
            + (self.BLOCKS_PER_LINE - 1) * self.block_gap
            + self.right_margin
        )

        ruler_font = ("TkDefaultFont", 8)
        pos_font = ("Courier New", 8, "bold")
        seq_font = ("Courier New", 10, "bold")
        ann_font = ("TkDefaultFont", 7, "bold")

        cur_y = 10.0
        for line_idx in range(total_lines):
            line_start_0 = line_idx * self.RESIDUES_PER_LINE
            line_end_0 = min(n, line_start_0 + self.RESIDUES_PER_LINE)
            line_count = max(0, line_end_0 - line_start_0)
            line_start_1 = line_start_0 + 1
            line_end_1 = line_end_0

            ruler_base = cur_y + self.ruler_h - 3
            tick_end = line_count if line_count > 0 else 1
            self.canvas.create_line(
                self._base_x_on_line(0),
                ruler_base,
                self._base_x_on_line(tick_end - 1) + self.char_w,
                ruler_base,
                fill="#78909c",
            )
            for off in range(line_count):
                pos_1 = line_start_0 + off + 1
                cx = self._base_x_on_line(off) + self.char_w / 2.0
                if pos_1 % 10 == 0:
                    self.canvas.create_text(
                        cx, cur_y + 5, text=str(pos_1), font=ruler_font, fill="#263238"
                    )
                    th = 8
                elif pos_1 % 5 == 0:
                    th = 5
                else:
                    th = 2
                self.canvas.create_line(cx, ruler_base - th, cx, ruler_base, fill="#546e7a")

            cur_y = ruler_base + 4

            vis_anns = [
                a
                for a in self.record.annotations
                if line_count > 0
                and any(
                    max(line_start_1, s) <= min(line_end_1, e)
                    for s, e in a.resolved_segments(n)
                )
            ]
            if vis_anns:
                for lane_i, ann in enumerate(vis_anns[:4]):
                    ty0 = cur_y + lane_i * (self.track_h + self.track_gap)
                    ty1 = ty0 + self.track_h
                    for seg_s, seg_e in ann.resolved_segments(n):
                        s_c = max(line_start_1, seg_s)
                        e_c = min(line_end_1, seg_e)
                        if s_c <= e_c:
                            fx0 = self._base_x_on_line(s_c - line_start_1)
                            fx1 = self._base_x_on_line(e_c - line_start_1) + self.char_w
                            self.canvas.create_rectangle(
                                fx0, ty0, fx1, ty1, fill=ann.color or "#1565c0", outline=""
                            )
                            if (fx1 - fx0) >= 22:
                                self.canvas.create_text(
                                    (fx0 + fx1) / 2.0,
                                    (ty0 + ty1) / 2.0,
                                    text=ann.label[:10],
                                    font=ann_font,
                                    fill="#ffffff",
                                )
                cur_y += min(4, len(vis_anns)) * (self.track_h + self.track_gap) + 2

            seq_y0 = cur_y
            seq_y1 = seq_y0 + self.seq_h
            mid_y = (seq_y0 + seq_y1) / 2.0

            if line_count > 0:
                self.canvas.create_text(
                    self.left_margin - 8,
                    mid_y,
                    anchor=tk.E,
                    text=str(line_start_1),
                    font=pos_font,
                    fill="#37474f",
                )

            for off in range(line_count):
                idx = line_start_0 + off
                pos_1 = idx + 1
                ch = seq[idx]
                x0 = self._base_x_on_line(off)
                x1 = x0 + self.char_w
                bg, fg = NUC_COLORS.get(ch, ("#ffffff", "#212121"))

                if self._pos_in_spans_1based(pos_1, self.excluded_spans):
                    bg = "#ffcdd2"
                elif self._pos_in_spans_1based(pos_1, self.target_spans):
                    bg = "#c8e6c9"
                elif self._pos_in_spans_1based(pos_1, self.included_spans):
                    bg = "#e3f2fd"

                if self.selection is not None and self.selection[0] <= idx <= self.selection[1]:
                    bg = "#fff59d"

                self.canvas.create_rectangle(x0, seq_y0, x1, seq_y1, fill=bg, outline="#eceff1")
                self.canvas.create_text(
                    (x0 + x1) / 2.0, mid_y, text=ch, fill=fg, font=seq_font
                )

            if line_count > 0:
                self.canvas.create_text(
                    self._base_x_on_line(line_count - 1) + self.char_w + 8,
                    mid_y,
                    anchor=tk.W,
                    text=str(line_end_1),
                    font=pos_font,
                    fill="#37474f",
                )

            self._line_layouts.append(
                {"start_0": line_start_0, "end_0": line_end_0, "seq_y0": seq_y0, "seq_y1": seq_y1}
            )
            cur_y = seq_y1 + self.line_bottom_pad

        self.canvas.configure(scrollregion=(0, 0, content_w, max(cur_y + 12, 160)))


class Primer3MainTab(ttk.Frame):
    """Primer3Plus 'Main' tab with read-only sequence selection, region lists, and oligo/overhang rows."""

    def __init__(
        self,
        parent: tk.Misc,
        record: SequenceRecord,
        initial_cfg: Primer3Config,
    ):
        super().__init__(parent, padding=8)
        self.record = record
        self.seq_len = max(1, len(sanitize_dna_seq(record.ungapped_sequence_str)))

        self._targets: list[tuple[int, int]] = list(initial_cfg.targets)
        self._excluded: list[tuple[int, int]] = list(initial_cfg.excluded_regions)
        self._included: list[tuple[int, int]] = list(initial_cfg.included_regions)

        self.pick_left_var = tk.BooleanVar(value=initial_cfg.pick_left)
        self.left_primer_var = tk.StringVar(value=initial_cfg.left_primer_seq)
        self.left_overhang_var = tk.StringVar(value=initial_cfg.left_5prime_overhang)

        self.pick_right_var = tk.BooleanVar(value=initial_cfg.pick_right)
        self.right_primer_var = tk.StringVar(value=initial_cfg.right_primer_seq)
        self.right_overhang_var = tk.StringVar(value=initial_cfg.right_5prime_overhang)

        self.pick_probe_var = tk.BooleanVar(value=initial_cfg.pick_internal_oligo)
        self.probe_seq_var = tk.StringVar(value=initial_cfg.internal_oligo_seq)

        self._build_ui()
        self._refresh_all_lists()

    def _build_ui(self) -> None:
        seq_box = ttk.LabelFrame(
            self,
            text=f"Template Sequence (Read-Only): {self.record.name} ({self.seq_len} nt — drag to select)",
            padding=4,
        )
        seq_box.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.selector = ReadOnlySequenceSelector(seq_box, self.record, height=180)
        self.selector.pack(fill=tk.BOTH, expand=True)

        regions_row = ttk.Frame(self, padding=(0, 6))
        regions_row.pack(side=tk.TOP, fill=tk.X)

        self.targets_lb = self._build_region_column(
            regions_row,
            col=0,
            title="Targets",
            add_label="Add Target",
            del_label="Delete Target",
            on_add=lambda: self._add_span(self._targets, "Target"),
            on_del=lambda: self._del_selected(self._targets, self.targets_lb),
        )
        self.excluded_lb = self._build_region_column(
            regions_row,
            col=1,
            title="Excluded Regions",
            add_label="Add Excluded",
            del_label="Delete Excluded",
            on_add=lambda: self._add_span(self._excluded, "Excluded Region"),
            on_del=lambda: self._del_selected(self._excluded, self.excluded_lb),
        )
        self.included_lb = self._build_region_column(
            regions_row,
            col=2,
            title="Included Regions",
            add_label="Add Included",
            del_label="Delete Included",
            on_add=lambda: self._add_span(self._included, "Included Region"),
            on_del=lambda: self._del_selected(self._included, self.included_lb),
        )
        regions_row.columnconfigure(0, weight=1)
        regions_row.columnconfigure(1, weight=1)
        regions_row.columnconfigure(2, weight=1)

        oligos_box = ttk.LabelFrame(self, text="Primers & Probe Specification", padding=8)
        oligos_box.pack(side=tk.TOP, fill=tk.X)

        r0 = ttk.Frame(oligos_box)
        r0.pack(side=tk.TOP, fill=tk.X, pady=2)
        ttk.Checkbutton(
            r0, text="Pick left primer or use:", variable=self.pick_left_var
        ).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Label(r0, text="Left primer").pack(side=tk.LEFT, padx=(0, 4))
        ttk.Entry(r0, textvariable=self.left_primer_var, width=22).pack(
            side=tk.LEFT, padx=(0, 10)
        )
        ttk.Label(r0, text="5' Overhang").pack(side=tk.LEFT, padx=(0, 4))
        ttk.Entry(r0, textvariable=self.left_overhang_var, width=14).pack(side=tk.LEFT)

        r1 = ttk.Frame(oligos_box)
        r1.pack(side=tk.TOP, fill=tk.X, pady=2)
        ttk.Checkbutton(
            r1, text="Pick right primer or use:", variable=self.pick_right_var
        ).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Label(r1, text="Right primer").pack(side=tk.LEFT, padx=(0, 4))
        ttk.Entry(r1, textvariable=self.right_primer_var, width=22).pack(
            side=tk.LEFT, padx=(0, 10)
        )
        ttk.Label(r1, text="5' Overhang").pack(side=tk.LEFT, padx=(0, 4))
        ttk.Entry(r1, textvariable=self.right_overhang_var, width=14).pack(side=tk.LEFT)

        r2 = ttk.Frame(oligos_box)
        r2.pack(side=tk.TOP, fill=tk.X, pady=2)
        ttk.Checkbutton(
            r2, text="Pick hybridization probe or use:", variable=self.pick_probe_var
        ).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Label(r2, text="Hybridization probe").pack(side=tk.LEFT, padx=(0, 4))
        ttk.Entry(r2, textvariable=self.probe_seq_var, width=30).pack(side=tk.LEFT)

    def _build_region_column(
        self,
        parent: tk.Misc,
        col: int,
        title: str,
        add_label: str,
        del_label: str,
        on_add,
        on_del,
    ) -> tk.Listbox:
        frame = ttk.LabelFrame(parent, text=title, padding=4)
        frame.grid(row=0, column=col, sticky="nsew", padx=(0 if col == 0 else 4, 0))

        lb = tk.Listbox(frame, height=3, selectmode=tk.EXTENDED, font=("Courier New", 9))
        lb.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        btns = ttk.Frame(frame)
        btns.pack(side=tk.TOP, fill=tk.X, pady=(4, 0))
        ttk.Button(btns, text=add_label, command=on_add).pack(side=tk.LEFT, padx=(0, 4))
        ttk.Button(btns, text=del_label, command=on_del).pack(side=tk.LEFT)
        return lb

    def _add_span(self, target_list: list[tuple[int, int]], kind_label: str) -> None:
        span = self.selector.get_selected_1based_range()
        if span is None:
            messagebox.showinfo(
                f"No Selection for {kind_label}",
                f"Drag across a sequence region in the view above before clicking '{kind_label}'.",
                parent=self,
            )
            return
        if span not in target_list:
            target_list.append(span)
        self._refresh_all_lists()

    def _del_selected(self, target_list: list[tuple[int, int]], lb: tk.Listbox) -> None:
        sel_indices = sorted(lb.curselection(), reverse=True)
        if not sel_indices:
            return
        for idx in sel_indices:
            if 0 <= idx < len(target_list):
                del target_list[idx]
        self._refresh_all_lists()

    def _refresh_all_lists(self) -> None:
        for lb, spans in (
            (self.targets_lb, self._targets),
            (self.excluded_lb, self._excluded),
            (self.included_lb, self._included),
        ):
            lb.delete(0, tk.END)
            for s, e in spans:
                lb.insert(tk.END, f"{s}..{e} ({e - s + 1} nt)")
        self.selector.set_region_overlays(self._targets, self._excluded, self._included)

    def apply_to_config(self, cfg: Primer3Config) -> None:
        cfg.targets = list(self._targets)
        cfg.excluded_regions = list(self._excluded)
        cfg.included_regions = list(self._included)
        cfg.pick_left = bool(self.pick_left_var.get())
        cfg.left_primer_seq = self.left_primer_var.get().strip().upper()
        cfg.left_5prime_overhang = self.left_overhang_var.get().strip().upper()
        cfg.pick_right = bool(self.pick_right_var.get())
        cfg.right_primer_seq = self.right_primer_var.get().strip().upper()
        cfg.right_5prime_overhang = self.right_overhang_var.get().strip().upper()
        cfg.pick_internal_oligo = bool(self.pick_probe_var.get())
        cfg.internal_oligo_seq = self.probe_seq_var.get().strip().upper()
