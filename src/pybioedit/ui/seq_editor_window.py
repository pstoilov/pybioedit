"""Dedicated single-sequence editor window with 10-nt block wrapping, ruler, and feature annotations."""

from __future__ import annotations

import re
import tkinter as tk
import tkinter.font as tkfont
from tkinter import colorchooser, messagebox, ttk
from typing import Callable

from ..constants import (
    AA_COLORS,
    ANNOTATION_COLOR_PALETTE,
    NUC_COLORS,
    NUCLEIC_ACID_FEATURE_TYPES,
    PROTEIN_FEATURE_TYPES,
)
from ..models import SequenceAnnotation, SequenceRecord
from ..config.preferences import load_preferences
from ..tools import Primer3Tool
from .plasmid_map_window import PlasmidMapWindow
from .sequence_print_window import SequencePrintExportWindow
from .primer3_dialog import Primer3OptionsDialog
from .tool_dialogs import ToolJobRunnerDialog, ToolParameterDialog

_HEX_COLOR_RE = re.compile(r"^#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{6})$")


def _contrast_text_color(hex_color: str) -> str:
    """Return '#ffffff' or '#111111' depending on perceptual luminance of hex_color."""
    h = hex_color.lstrip("#")
    if len(h) == 3:
        h = "".join(c * 2 for c in h)
    if len(h) != 6:
        return "#ffffff"
    try:
        r = int(h[0:2], 16)
        g = int(h[2:4], 16)
        b = int(h[4:6], 16)
    except ValueError:
        return "#ffffff"
    luminance = 0.299 * r + 0.587 * g + 0.114 * b
    return "#111111" if luminance > 155 else "#ffffff"


def _normalize_hex(raw: str) -> str | None:
    s = raw.strip()
    if not s:
        return None
    if not s.startswith("#"):
        s = "#" + s
    if not _HEX_COLOR_RE.match(s):
        return None
    if len(s) == 4:
        s = "#" + "".join(c * 2 for c in s[1:])
    return s.lower()


class AnnotationDialog(tk.Toplevel):
    """Modal dialog to create or edit a sequence feature annotation."""

    def __init__(
        self,
        parent: tk.Misc,
        seq_len: int,
        seq_type: str = "DNA",
        available_types: list[str] | None = None,
        initial_start: int | None = None,
        initial_end: int | None = None,
        existing: SequenceAnnotation | None = None,
        on_add_custom_type: Callable[[str], None] | None = None,
    ):
        super().__init__(parent)
        self.title("Edit Annotation" if existing is not None else "Add Annotation")
        self.resizable(False, False)
        self.transient(parent)
        self.grab_set()

        self.seq_len = max(0, seq_len)
        self.seq_type = seq_type
        self.on_add_custom_type = on_add_custom_type
        self.result: SequenceAnnotation | None = None

        base_types = (
            list(available_types)
            if available_types is not None
            else (
                list(NUCLEIC_ACID_FEATURE_TYPES)
                if seq_type == "DNA"
                else list(PROTEIN_FEATURE_TYPES)
            )
        )
        if existing is not None and existing.category and existing.category not in base_types:
            base_types.append(existing.category)
        self.type_options = sorted(dict.fromkeys(base_types), key=lambda s: s.lower())

        self._label_manually_edited = existing is not None
        self._syncing_label = False

        self.name_var = tk.StringVar(value=existing.name if existing else "")
        self.label_var = tk.StringVar(value=existing.label if existing else "")
        self.type_var = tk.StringVar(value=existing.category if existing else "")
        self.custom_type_var = tk.StringVar(value="")
        self.save_custom_type_var = tk.BooleanVar(value=False)
        self.strand_var = tk.StringVar(
            value=existing.strand if (existing and existing.strand in ("+", "-")) else ""
        )
        init_color = (
            existing.color
            if (existing and _normalize_hex(existing.color))
            else ANNOTATION_COLOR_PALETTE[0]
        )
        self.color_var = tk.StringVar(value=init_color)

        self._segment_rows: list[tuple[ttk.Frame, tk.StringVar, tk.StringVar]] = []

        self._build_ui(existing, initial_start, initial_end)

        self.name_var.trace_add("write", self._on_name_changed)
        self.label_var.trace_add("write", self._on_label_changed)
        self.color_var.trace_add("write", self._on_color_changed)

        self.protocol("WM_DELETE_WINDOW", self._on_cancel)
        self.bind("<Escape>", lambda _e: self._on_cancel())
        self.update_idletasks()
        self._center_over_parent(parent)
        self._name_entry.focus_set()

    def _center_over_parent(self, parent: tk.Misc) -> None:
        try:
            px = parent.winfo_rootx()
            py = parent.winfo_rooty()
            pw = parent.winfo_width()
            ph = parent.winfo_height()
            w = self.winfo_width()
            h = self.winfo_height()
            x = max(20, px + (pw - w) // 2)
            y = max(20, py + (ph - h) // 2)
            self.geometry(f"+{x}+{y}")
        except tk.TclError:
            pass

    def _build_ui(
        self,
        existing: SequenceAnnotation | None,
        initial_start: int | None,
        initial_end: int | None,
    ) -> None:
        outer = ttk.Frame(self, padding=14)
        outer.pack(fill=tk.BOTH, expand=True)

        row_idx = 0

        # (4.1.1) Name (required)
        ttk.Label(outer, text="Name *:", font=("TkDefaultFont", 9, "bold")).grid(
            row=row_idx, column=0, sticky=tk.W, pady=4, padx=(0, 8)
        )
        self._name_entry = ttk.Entry(outer, textvariable=self.name_var, width=36)
        self._name_entry.grid(row=row_idx, column=1, columnspan=2, sticky=tk.EW, pady=4)
        row_idx += 1

        # (4.1.2) Label (required, max 12 chars, defaults to Name if <= 12 chars)
        ttk.Label(outer, text="Label * (max 12):", font=("TkDefaultFont", 9, "bold")).grid(
            row=row_idx, column=0, sticky=tk.W, pady=4, padx=(0, 8)
        )
        label_box = ttk.Frame(outer)
        label_box.grid(row=row_idx, column=1, columnspan=2, sticky=tk.EW, pady=4)
        self._label_entry = ttk.Entry(label_box, textvariable=self.label_var, width=18)
        self._label_entry.pack(side=tk.LEFT)
        self._label_count_lbl = ttk.Label(
            label_box,
            text=f"{len(self.label_var.get())}/12 chars",
            foreground="#546e7a",
        )
        self._label_count_lbl.pack(side=tk.LEFT, padx=(8, 0))
        row_idx += 1

        # (4.1.3) Type (not required, alphabetical, custom entry when Other selected)
        ttk.Label(outer, text="Type:").grid(
            row=row_idx, column=0, sticky=tk.W, pady=4, padx=(0, 8)
        )
        self._type_cb = ttk.Combobox(
            outer,
            textvariable=self.type_var,
            values=self.type_options,
            width=33,
            state="readonly",
        )
        self._type_cb.grid(row=row_idx, column=1, columnspan=2, sticky=tk.EW, pady=4)
        self._type_cb.bind("<<ComboboxSelected>>", self._on_type_selected)
        row_idx += 1

        # Custom feature type controls (enabled only when "Other" is selected)
        ttk.Label(outer, text="Custom Type:").grid(
            row=row_idx, column=0, sticky=tk.W, pady=3, padx=(0, 8)
        )
        custom_frame = ttk.Frame(outer)
        custom_frame.grid(row=row_idx, column=1, columnspan=2, sticky=tk.EW, pady=3)
        self._custom_type_entry = ttk.Entry(
            custom_frame,
            textvariable=self.custom_type_var,
            width=22,
            state=tk.DISABLED,
        )
        self._custom_type_entry.pack(side=tk.LEFT)
        self._save_custom_chk = ttk.Checkbutton(
            custom_frame,
            text="Add to drop-down menu",
            variable=self.save_custom_type_var,
            state=tk.DISABLED,
        )
        self._save_custom_chk.pack(side=tk.LEFT, padx=(8, 0))
        row_idx += 1

        # (4.1.4) Start, End segments & Strand
        seg_header = ttk.Frame(outer)
        seg_header.grid(row=row_idx, column=0, columnspan=3, sticky=tk.EW, pady=(8, 2))
        ttk.Label(
            seg_header,
            text="Segments (1-based Start – End) *:",
            font=("TkDefaultFont", 9, "bold"),
        ).pack(side=tk.LEFT)
        ttk.Button(
            seg_header,
            text="+ Add segment",
            width=14,
            command=lambda: self._add_segment_row("", ""),
        ).pack(side=tk.RIGHT)
        row_idx += 1

        self._segments_container = ttk.Frame(outer)
        self._segments_container.grid(
            row=row_idx, column=0, columnspan=3, sticky=tk.EW, pady=(2, 6)
        )
        row_idx += 1

        if existing is not None and existing.segments:
            for s_pos, e_pos in existing.segments:
                self._add_segment_row(str(s_pos), str(e_pos))
        else:
            s_init = str(initial_start) if initial_start is not None else "1"
            e_init = (
                str(initial_end)
                if initial_end is not None
                else (str(self.seq_len) if self.seq_len > 0 else "1")
            )
            self._add_segment_row(s_init, e_init)

        # Strand (not required)
        ttk.Label(outer, text="Strand:").grid(
            row=row_idx, column=0, sticky=tk.W, pady=4, padx=(0, 8)
        )
        strand_frame = ttk.Frame(outer)
        strand_frame.grid(row=row_idx, column=1, columnspan=2, sticky=tk.W, pady=4)
        ttk.Radiobutton(
            strand_frame, text="None", variable=self.strand_var, value=""
        ).pack(side=tk.LEFT, padx=(0, 10))
        ttk.Radiobutton(
            strand_frame, text="+ (Forward)", variable=self.strand_var, value="+"
        ).pack(side=tk.LEFT, padx=(0, 10))
        ttk.Radiobutton(
            strand_frame, text="- (Reverse)", variable=self.strand_var, value="-"
        ).pack(side=tk.LEFT)
        row_idx += 1

        # (4.1.5) Color Palette + Hex Code Entry
        ttk.Label(outer, text="Color:").grid(
            row=row_idx, column=0, sticky=tk.NW, pady=6, padx=(0, 8)
        )
        color_outer = ttk.Frame(outer)
        color_outer.grid(row=row_idx, column=1, columnspan=2, sticky=tk.EW, pady=6)

        swatch_grid = ttk.Frame(color_outer)
        swatch_grid.pack(side=tk.TOP, anchor=tk.W)
        for idx, hex_val in enumerate(ANNOTATION_COLOR_PALETTE):
            btn = tk.Button(
                swatch_grid,
                bg=hex_val,
                activebackground=hex_val,
                width=2,
                height=1,
                relief=tk.RAISED,
                bd=1,
                cursor="hand2",
                command=lambda c=hex_val: self._select_palette_color(c),
            )
            btn.grid(row=idx // 8, column=idx % 8, padx=2, pady=2)

        hex_row = ttk.Frame(color_outer)
        hex_row.pack(side=tk.TOP, anchor=tk.W, pady=(6, 0))
        ttk.Label(hex_row, text="Hex:").pack(side=tk.LEFT, padx=(0, 4))
        self._hex_entry = ttk.Entry(hex_row, textvariable=self.color_var, width=10)
        self._hex_entry.pack(side=tk.LEFT)
        self._color_preview = tk.Label(
            hex_row,
            text="  Preview  ",
            bg=self.color_var.get(),
            fg=_contrast_text_color(self.color_var.get()),
            relief=tk.SOLID,
            bd=1,
            font=("TkDefaultFont", 8, "bold"),
        )
        self._color_preview.pack(side=tk.LEFT, padx=(8, 6))
        ttk.Button(
            hex_row, text="Custom...", width=9, command=self._open_color_chooser
        ).pack(side=tk.LEFT)
        row_idx += 1

        # (4.1.6) Notes (not required)
        ttk.Label(outer, text="Notes:").grid(
            row=row_idx, column=0, sticky=tk.NW, pady=4, padx=(0, 8)
        )
        self._notes_text = tk.Text(outer, width=36, height=4, font=("TkDefaultFont", 9))
        self._notes_text.grid(row=row_idx, column=1, columnspan=2, sticky=tk.EW, pady=4)
        if existing and existing.notes:
            self._notes_text.insert("1.0", existing.notes)
        row_idx += 1

        # Action buttons
        btn_row = ttk.Frame(outer)
        btn_row.grid(row=row_idx, column=0, columnspan=3, sticky=tk.E, pady=(12, 0))
        ttk.Button(btn_row, text="Cancel", width=10, command=self._on_cancel).pack(
            side=tk.RIGHT, padx=(6, 0)
        )
        ttk.Button(btn_row, text="Save Annotation", width=16, command=self._on_save).pack(
            side=tk.RIGHT
        )

    def _add_segment_row(self, start_val: str, end_val: str) -> None:
        row_frame = ttk.Frame(self._segments_container)
        row_frame.pack(side=tk.TOP, fill=tk.X, pady=2)

        idx = len(self._segment_rows) + 1
        s_var = tk.StringVar(value=start_val)
        e_var = tk.StringVar(value=end_val)

        ttk.Label(row_frame, text=f"Seg {idx}:", width=6).pack(side=tk.LEFT)
        ttk.Label(row_frame, text="Start:").pack(side=tk.LEFT, padx=(2, 4))
        s_entry = ttk.Entry(row_frame, textvariable=s_var, width=8)
        s_entry.pack(side=tk.LEFT)

        ttk.Label(row_frame, text="End:").pack(side=tk.LEFT, padx=(10, 4))
        e_entry = ttk.Entry(row_frame, textvariable=e_var, width=8)
        e_entry.pack(side=tk.LEFT)

        if idx == 1:
            ttk.Button(
                row_frame,
                text="+",
                width=3,
                command=lambda: self._add_segment_row("", ""),
            ).pack(side=tk.LEFT, padx=(8, 0))
        else:
            ttk.Button(
                row_frame,
                text="×",
                width=3,
                command=lambda rf=row_frame: self._remove_segment_row(rf),
            ).pack(side=tk.LEFT, padx=(8, 0))

        self._segment_rows.append((row_frame, s_var, e_var))

    def _remove_segment_row(self, target_frame: ttk.Frame) -> None:
        if len(self._segment_rows) <= 1:
            return
        self._segment_rows = [
            item for item in self._segment_rows if item[0] is not target_frame
        ]
        target_frame.destroy()
        for idx, (rf, _, _) in enumerate(self._segment_rows, start=1):
            children = rf.winfo_children()
            if children and isinstance(children[0], ttk.Label):
                children[0].configure(text=f"Seg {idx}:")

    def _on_name_changed(self, *_args) -> None:
        name_val = self.name_var.get().strip()
        if not self._label_manually_edited:
            self._syncing_label = True
            self.label_var.set(name_val[:12] if len(name_val) <= 12 else name_val[:12])
            self._syncing_label = False

    def _on_label_changed(self, *_args) -> None:
        val = self.label_var.get()
        if len(val) > 12:
            self._syncing_label = True
            self.label_var.set(val[:12])
            self._syncing_label = False
            val = self.label_var.get()
        if not self._syncing_label:
            self._label_manually_edited = True
        self._label_count_lbl.configure(text=f"{len(val)}/12 chars")

    def _on_type_selected(self, _event=None) -> None:
        is_other = self.type_var.get().strip().lower() == "other"
        state = tk.NORMAL if is_other else tk.DISABLED
        self._custom_type_entry.configure(state=state)
        self._save_custom_chk.configure(state=state)
        if is_other:
            self._custom_type_entry.focus_set()

    def _select_palette_color(self, hex_val: str) -> None:
        self.color_var.set(hex_val)

    def _on_color_changed(self, *_args) -> None:
        norm = _normalize_hex(self.color_var.get())
        if norm is not None:
            self._color_preview.configure(
                bg=norm, fg=_contrast_text_color(norm)
            )

    def _open_color_chooser(self) -> None:
        current = _normalize_hex(self.color_var.get()) or ANNOTATION_COLOR_PALETTE[0]
        chosen = colorchooser.askcolor(color=current, title="Select Feature Color", parent=self)
        if chosen and chosen[1]:
            self.color_var.set(chosen[1].lower())

    def _on_save(self) -> None:
        name_val = self.name_var.get().strip()
        if not name_val:
            messagebox.showwarning("Missing Name", "Feature Name is required.", parent=self)
            self._name_entry.focus_set()
            return

        label_val = self.label_var.get().strip()
        if not label_val:
            if len(name_val) <= 12:
                label_val = name_val
            else:
                messagebox.showwarning(
                    "Missing Label",
                    "Feature Label is required (maximum 12 characters).",
                    parent=self,
                )
                self._label_entry.focus_set()
                return
        if len(label_val) > 12:
            messagebox.showwarning(
                "Label Too Long",
                "Feature Label cannot exceed 12 characters.",
                parent=self,
            )
            self._label_entry.focus_set()
            return

        selected_type = self.type_var.get().strip()
        if selected_type.lower() == "other":
            custom_val = self.custom_type_var.get().strip()
            if custom_val:
                selected_type = custom_val
                if self.save_custom_type_var.get() and self.on_add_custom_type is not None:
                    self.on_add_custom_type(custom_val)

        parsed_segments: list[tuple[int, int]] = []
        for idx, (_rf, s_var, e_var) in enumerate(self._segment_rows, start=1):
            s_str = s_var.get().strip()
            e_str = e_var.get().strip()
            if not s_str or not e_str:
                messagebox.showwarning(
                    "Missing Coordinates",
                    f"Segment {idx} requires both Start and End positions.",
                    parent=self,
                )
                return
            try:
                s_int = int(s_str)
                e_int = int(e_str)
            except ValueError:
                messagebox.showwarning(
                    "Invalid Coordinates",
                    f"Segment {idx} Start and End must be integers.",
                    parent=self,
                )
                return
            if s_int < 1 or e_int < s_int:
                messagebox.showwarning(
                    "Invalid Range",
                    f"Segment {idx} must satisfy 1 <= Start <= End.",
                    parent=self,
                )
                return
            if self.seq_len > 0 and e_int > self.seq_len:
                messagebox.showwarning(
                    "Out of Bounds",
                    f"Segment {idx} End ({e_int}) exceeds sequence length ({self.seq_len}).",
                    parent=self,
                )
                return
            parsed_segments.append((s_int, e_int))

        parsed_segments.sort(key=lambda pair: (pair[0], pair[1]))
        for i in range(1, len(parsed_segments)):
            prev_s, prev_e = parsed_segments[i - 1]
            cur_s, cur_e = parsed_segments[i]
            if cur_s <= prev_e:
                messagebox.showwarning(
                    "Overlapping Segments",
                    f"Segments ({prev_s}–{prev_e}) and ({cur_s}–{cur_e}) overlap. "
                    "Multiple segments must be non-overlapping.",
                    parent=self,
                )
                return

        color_norm = _normalize_hex(self.color_var.get())
        if color_norm is None:
            messagebox.showwarning(
                "Invalid Color",
                "Please enter a valid hex color code (e.g., #1565c0).",
                parent=self,
            )
            self._hex_entry.focus_set()
            return

        strand_val = self.strand_var.get().strip()
        strand_opt = strand_val if strand_val in ("+", "-") else None
        notes_val = self._notes_text.get("1.0", tk.END).strip()

        self.result = SequenceAnnotation(
            name=name_val,
            label=label_val,
            start=parsed_segments[0][0],
            end=parsed_segments[-1][1],
            category=selected_type,
            color=color_norm,
            notes=notes_val,
            strand=strand_opt,
            segments=parsed_segments,
        )
        self.destroy()

    def _on_cancel(self) -> None:
        self.result = None
        self.destroy()


class SequenceEditorWindow(tk.Toplevel):
    """Single-sequence editing window displaying blocks of 10 residues wrapped every 50 residues."""

    BLOCK_SIZE = 10
    BLOCKS_PER_LINE = 5
    RESIDUES_PER_LINE = BLOCK_SIZE * BLOCKS_PER_LINE  # 50

    def __init__(
        self,
        parent: tk.Misc,
        record: SequenceRecord,
        seq_type: str = "DNA",
        on_close_callback: Callable[[SequenceRecord], None] | None = None,
    ):
        super().__init__(parent)
        self.record = record.clone()
        self._initial_signature = (
            self.record.name,
            list(self.record.seq),
            [a.clone() for a in self.record.annotations],
        )
        self.on_close_callback = on_close_callback
        self._closed = False

        self.undo_stack: list[tuple[list[str], list[SequenceAnnotation]]] = []
        self.redo_stack: list[tuple[list[str], list[SequenceAnnotation]]] = []

        self.seq_type_var = tk.StringVar(
            value="AA" if (record.is_toggled_protein or seq_type == "AA") else "DNA"
        )
        self.edit_mode_var = tk.StringVar(value="insert")

        self.custom_nuc_types: list[str] = list(NUCLEIC_ACID_FEATURE_TYPES)
        self.custom_aa_types: list[str] = list(PROTEIN_FEATURE_TYPES)

        self.cursor_pos: int = 0  # 0-based insertion/cursor index in [0, len(seq)]
        self.selection: tuple[int, int] | None = None  # (start_idx, end_idx) 0-based inclusive
        self._drag_anchor: int | None = None

        self.char_w = 13
        self.seq_h = 22
        self.block_gap = 12
        self.left_margin = 64
        self.right_margin = 64
        self.ruler_h = 24
        self.track_h = 18
        self.track_gap = 3
        self.line_bottom_pad = 14

        self._line_layouts: list[dict] = []
        self._ann_hitboxes: list[tuple[float, float, float, float, int]] = []
        self._hover_tooltip: tuple[int, int, str] | None = None

        self.title(f"PyBioEdit — Sequence Editor: {self.record.name}")
        self.geometry("980x680")
        self.minsize(780, 480)
        self.protocol("WM_DELETE_WINDOW", self.close_and_apply)

        self._build_toolbar()
        self._build_workspace()
        self._bind_shortcuts()
        self.redraw()

    def _build_toolbar(self) -> None:
        tb = ttk.Frame(self, padding=(6, 4))
        tb.pack(side=tk.TOP, fill=tk.X)

        ttk.Button(
            tb, text="Apply & Close", width=13, command=self.close_and_apply
        ).pack(side=tk.LEFT, padx=2)
        ttk.Separator(tb, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=6)

        ttk.Label(tb, text="Name:").pack(side=tk.LEFT, padx=(0, 2))
        self.seq_name_var = tk.StringVar(value=self.record.name)
        name_entry = ttk.Entry(tb, textvariable=self.seq_name_var, width=18)
        name_entry.pack(side=tk.LEFT, padx=(0, 2))
        self.seq_name_var.trace_add("write", self._on_seq_name_changed)
        ttk.Separator(tb, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=6)

        ttk.Button(tb, text="Undo", width=6, command=self.undo).pack(side=tk.LEFT, padx=2)
        ttk.Button(tb, text="Redo", width=6, command=self.redo).pack(side=tk.LEFT, padx=2)
        ttk.Button(tb, text="Cut", width=5, command=self.cut_selection).pack(side=tk.LEFT, padx=2)
        ttk.Button(tb, text="Copy", width=6, command=self.copy_selection).pack(side=tk.LEFT, padx=2)
        ttk.Button(tb, text="Paste", width=6, command=self.paste_at_cursor).pack(side=tk.LEFT, padx=2)

        ttk.Separator(tb, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=6)

        ttk.Label(tb, text="Typing:").pack(side=tk.LEFT, padx=(0, 2))
        ttk.Radiobutton(
            tb, text="Insert", variable=self.edit_mode_var, value="insert", command=self.redraw
        ).pack(side=tk.LEFT)
        ttk.Radiobutton(
            tb,
            text="Overwrite",
            variable=self.edit_mode_var,
            value="overwrite",
            command=self.redraw,
        ).pack(side=tk.LEFT, padx=(2, 0))

        ttk.Separator(tb, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=6)

        type_cb = ttk.Combobox(
            tb,
            textvariable=self.seq_type_var,
            values=["DNA", "AA"],
            width=5,
            state="readonly",
        )
        type_cb.pack(side=tk.LEFT)
        type_cb.bind("<<ComboboxSelected>>", lambda _e: self.redraw())

        ttk.Separator(tb, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=6)

        # (4.1) Toolbar button labeled "Add Annotation"
        ttk.Button(
            tb,
            text="Add Annotation",
            width=15,
            command=self.open_add_annotation_dialog,
        ).pack(side=tk.LEFT, padx=2)
        ttk.Button(
            tb,
            text="Map",
            width=6,
            command=self.open_plasmid_map,
        ).pack(side=tk.LEFT, padx=2)
        ttk.Button(
            tb,
            text="Primers",
            width=8,
            command=self.open_primer3_designer,
        ).pack(side=tk.LEFT, padx=2)
        ttk.Button(
            tb,
            text="Features",
            width=9,
            command=self.open_features_list_window,
        ).pack(side=tk.LEFT, padx=2)
        ttk.Button(
            tb,
            text="Export...",
            width=9,
            command=self.open_print_export_window,
        ).pack(side=tk.LEFT, padx=2)

        ttk.Button(tb, text="Zoom +", width=7, command=lambda: self.zoom(1)).pack(
            side=tk.RIGHT, padx=2
        )
        ttk.Button(tb, text="Zoom -", width=7, command=lambda: self.zoom(-1)).pack(
            side=tk.RIGHT, padx=2
        )

    def _build_workspace(self) -> None:
        container = ttk.Frame(self)
        container.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.canvas = tk.Canvas(
            container, bg="#ffffff", highlightthickness=0, cursor="xterm", takefocus=1
        )
        self.vbar = ttk.Scrollbar(container, orient=tk.VERTICAL, command=self.canvas.yview)
        self.hbar = ttk.Scrollbar(container, orient=tk.HORIZONTAL, command=self.canvas.xview)
        self.canvas.configure(yscrollcommand=self.vbar.set, xscrollcommand=self.hbar.set)

        self.canvas.grid(row=0, column=0, sticky="nsew")
        self.vbar.grid(row=0, column=1, sticky="ns")
        self.hbar.grid(row=1, column=0, sticky="ew")

        container.rowconfigure(0, weight=1)
        container.columnconfigure(0, weight=1)

        self.canvas.bind("<Configure>", lambda _e: self.redraw())
        self.canvas.bind("<Motion>", self._on_mouse_move)
        self.canvas.bind("<Leave>", self._on_mouse_leave)
        self.canvas.bind("<Button-1>", self._on_mouse_down)
        self.canvas.bind("<B1-Motion>", self._on_mouse_drag)
        self.canvas.bind("<ButtonRelease-1>", self._on_mouse_up)
        self.canvas.bind("<Double-Button-1>", self._on_double_click)
        self.canvas.bind("<Button-3>", self._on_right_click)
        if self.tk.call("tk", "windowingsystem") == "aqua":
            self.canvas.bind("<Button-2>", self._on_right_click)
        self.canvas.bind("<MouseWheel>", self._on_mouse_wheel)
        self.canvas.bind("<Button-4>", lambda _e: self.canvas.yview_scroll(-3, "units"))
        self.canvas.bind("<Button-5>", lambda _e: self.canvas.yview_scroll(3, "units"))

        self.status_var = tk.StringVar(value="Ready")
        status_bar = ttk.Label(
            self, textvariable=self.status_var, relief=tk.SUNKEN, anchor=tk.W, padding=(6, 2)
        )
        status_bar.pack(side=tk.BOTTOM, fill=tk.X)

    def _is_text_input(self, widget: tk.Misc | None) -> bool:
        return isinstance(widget, (ttk.Combobox, tk.Entry, ttk.Entry, tk.Text))

    def _bind_shortcuts(self) -> None:
        self.bind("<Control-w>", lambda _e: self.close_and_apply())
        self.bind(
            "<Control-z>",
            lambda e: None if self._is_text_input(e.widget) else self.undo(),
        )
        self.bind(
            "<Control-y>",
            lambda e: None if self._is_text_input(e.widget) else self.redo(),
        )
        self.bind(
            "<Control-Y>",
            lambda e: None if self._is_text_input(e.widget) else self.redo(),
        )
        self.bind(
            "<Control-x>",
            lambda e: None if self._is_text_input(e.widget) else self.cut_selection(),
        )
        self.bind(
            "<Control-c>",
            lambda e: None if self._is_text_input(e.widget) else self.copy_selection(),
        )
        self.bind(
            "<Control-v>",
            lambda e: None if self._is_text_input(e.widget) else self.paste_at_cursor(),
        )
        self.bind(
            "<Insert>",
            lambda e: None if self._is_text_input(e.widget) else self.toggle_edit_mode(),
        )
        self.bind(
            "<Left>",
            lambda e: None if self._is_text_input(e.widget) else self._move_cursor(-1, False),
        )
        self.bind(
            "<Right>",
            lambda e: None if self._is_text_input(e.widget) else self._move_cursor(1, False),
        )
        self.bind(
            "<Shift-Left>",
            lambda e: None if self._is_text_input(e.widget) else self._move_cursor(-1, True),
        )
        self.bind(
            "<Shift-Right>",
            lambda e: None if self._is_text_input(e.widget) else self._move_cursor(1, True),
        )
        self.bind(
            "<Up>",
            lambda e: None
            if self._is_text_input(e.widget)
            else self._move_cursor(-rpl, False),
        )
        self.bind(
            "<Down>",
            lambda e: None
            if self._is_text_input(e.widget)
            else self._move_cursor(rpl, False),
        )
        self.bind(
            "<Home>",
            lambda e: None
            if self._is_text_input(e.widget)
            else self._set_cursor(
                (self.cursor_pos // rpl) * rpl
            ),
        )
        self.bind(
            "<End>",
            lambda e: None
            if self._is_text_input(e.widget)
            else self._set_cursor(
                min(
                    len(self.record.seq),
                    ((self.cursor_pos // rpl) + 1)
                    * rpl,
                )
            ),
        )
        self.bind("<space>", self._on_space_key)
        self.bind(
            "<BackSpace>",
            lambda e: None if self._is_text_input(e.widget) else self.backspace_at_cursor(),
        )
        self.bind(
            "<Delete>",
            lambda e: None if self._is_text_input(e.widget) else self.delete_at_cursor(),
        )
        self.bind("<Key>", self._on_char_key)

    def _on_mouse_wheel(self, event) -> None:
        delta = -1 if event.delta > 0 else 1
        self.canvas.yview_scroll(delta * 3, "units")

    def zoom(self, delta: int) -> None:
        self.char_w = max(9, min(24, self.char_w + delta))
        self.seq_h = max(16, min(32, self.seq_h + delta))
        self.redraw()

    def toggle_edit_mode(self) -> str:
        self.edit_mode_var.set(
            "overwrite" if self.edit_mode_var.get() == "insert" else "insert"
        )
        self.redraw()
        return "break"

    def _push_undo(self) -> None:
        self.undo_stack.append(
            (list(self.record.seq), [a.clone() for a in self.record.annotations])
        )
        if len(self.undo_stack) > 50:
            self.undo_stack.pop(0)
        self.redo_stack.clear()

    def undo(self) -> str:
        if not self.undo_stack:
            return "break"
        self.redo_stack.append(
            (list(self.record.seq), [a.clone() for a in self.record.annotations])
        )
        seq_snap, ann_snap = self.undo_stack.pop()
        self.record.seq = seq_snap
        self.record.annotations = ann_snap
        self.cursor_pos = max(0, min(len(self.record.seq), self.cursor_pos))
        self.selection = None
        self.redraw()
        return "break"

    def redo(self) -> str:
        if not self.redo_stack:
            return "break"
        self.undo_stack.append(
            (list(self.record.seq), [a.clone() for a in self.record.annotations])
        )
        seq_snap, ann_snap = self.redo_stack.pop()
        self.record.seq = seq_snap
        self.record.annotations = ann_snap
        self.cursor_pos = max(0, min(len(self.record.seq), self.cursor_pos))
        self.selection = None
        self.redraw()
        return "break"

    def _set_cursor(self, pos: int) -> str:
        self.cursor_pos = max(0, min(len(self.record.seq), pos))
        self.selection = None
        self.redraw()
        return "break"

    def jump_to_ungapped_position(self, bp_pos_1: int) -> None:
        """Move cursor to the 1-based ungapped coordinate bp_pos_1 and scroll it into view."""
        if bp_pos_1 <= 1 or not self.record.seq:
            target_idx = 0
        else:
            ug = 0
            target_idx = len(self.record.seq)
            for idx, ch in enumerate(self.record.seq):
                if ch not in ("-", "."):
                    ug += 1
                    if ug == bp_pos_1:
                        target_idx = idx
                        break
        self.cursor_pos = max(0, min(len(self.record.seq), target_idx))
        self.selection = None
        self.redraw()
        line_idx = self.cursor_pos // self._effective_residues_per_line()
        total_lines = max(1, (len(self.record.seq) + self._effective_residues_per_line() - 1) // self._effective_residues_per_line())
        self.canvas.yview_moveto(max(0.0, min(1.0, line_idx / float(total_lines))))
        try:
            self.deiconify()
            self.lift()
            self.focus_force()
        except tk.TclError:
            pass
        self.status_var.set(f"Jumped to position {bp_pos_1} in {self.record.name}.")

    def open_primer3_designer(self) -> ToolJobRunnerDialog | None:
        """Launch Primer3 dialog prefilled with any currently selected target span."""
        if self.seq_type_var.get() == "AA" or self.record.is_toggled_protein:
            messagebox.showinfo(
                "Nucleic Acid Required",
                "Primer3 primer design requires a nucleic acid sequence.",
                parent=self,
            )
            return None

        prefill: tuple[int, int] | None = None
        if self.selection is not None:
            prefill = (self.selection[0] + 1, self.selection[1] + 1)

        prefs = getattr(getattr(self.master, "session", None), "preferences", None) or load_preferences()
        plugin = Primer3Tool()
        from ..tools.primer3_config import Primer3Config
        init_cfg = Primer3Config(targets=[prefill] if prefill is not None else [])
        dlg = Primer3OptionsDialog(
            self,
            records=[self.record],
            default_row=0,
            initial_cfg=init_cfg,
        )
        self.wait_window(dlg)
        if dlg.result_spec is None:
            return None

        def _apply_primers(ann_map: dict[str, list[SequenceAnnotation]]) -> None:
            new_anns = ann_map.get(self.record.name) or next(iter(ann_map.values()), [])
            if new_anns and not self.record.locked:
                self._push_undo()
                for ann in new_anns:
                    self.record.annotations.append(ann.clone())
                self.redraw()
                self.status_var.set(f"Added {len(new_anns)} Primer3 annotation(s) to {self.record.name}.")

        return ToolJobRunnerDialog(
            self,
            plugin=plugin,
            spec=dlg.result_spec,
            preferences=prefs,
            on_apply_annotations=_apply_primers,
        )

    def open_print_export_window(self) -> SequencePrintExportWindow:
        is_prot = bool(self.seq_type_var.get() == "AA" or self.record.is_toggled_protein)
        return SequencePrintExportWindow(self, record=self.record, is_protein=is_prot)

    def open_plasmid_map(self) -> PlasmidMapWindow | None:
        """Open interactive Circular/Linear Plasmid & Feature Map for this sequence."""
        if self.seq_type_var.get() == "AA" or self.record.is_toggled_protein:
            messagebox.showinfo(
                "Nucleic Acid Required",
                "Plasmid / feature schematics are available for nucleic acid sequences.",
                parent=self,
            )
            return None
        return PlasmidMapWindow(
            self,
            record=self.record,
            on_jump_to_position=self.jump_to_ungapped_position,
        )

    def _move_cursor(self, delta: int, extend_selection: bool) -> str:
        n = len(self.record.seq)
        if extend_selection and n > 0:
            if self.selection is None:
                anchor = min(n - 1, self.cursor_pos)
            else:
                s0, s1 = self.selection
                anchor = s0 if self.cursor_pos == s1 else s1
            new_c = max(0, min(n - 1, self.cursor_pos + delta))
            self.cursor_pos = new_c
            self.selection = (min(anchor, new_c), max(anchor, new_c))
        else:
            self.cursor_pos = max(0, min(n, self.cursor_pos + delta))
            self.selection = None
        self.redraw()
        return "break"

    def _on_space_key(self, event):
        if self._is_text_input(event.widget):
            return None
        self._apply_typed_char("-")
        return "break"

    def _on_char_key(self, event) -> None:
        if self._is_text_input(event.widget):
            return
        if event.state & 0x0004:
            return
        if not event.char:
            return
        ch = event.char.upper()
        if not re.match(r"^[A-Z\*\-\.]$", ch):
            return
        self._apply_typed_char(ch)

    def _apply_typed_char(self, ch: str) -> None:
        if self.record.locked:
            self.status_var.set(f"Sequence '{self.record.name}' is locked.")
            return
        self._push_undo()
        if self.selection is not None:
            s0, s1 = self.selection
            self.record.seq[s0 : s1 + 1] = [ch]
            self.cursor_pos = s0 + 1
            self.selection = None
        elif self.edit_mode_var.get() == "overwrite" and self.cursor_pos < len(self.record.seq):
            self.record.seq[self.cursor_pos] = ch
            self.cursor_pos += 1
        else:
            self.record.seq.insert(self.cursor_pos, ch)
            self.cursor_pos += 1
        self.redraw()

    def backspace_at_cursor(self) -> str:
        if self.record.locked:
            return "break"
        if self.selection is not None:
            s0, s1 = self.selection
            self._push_undo()
            del self.record.seq[s0 : s1 + 1]
            self.cursor_pos = s0
            self.selection = None
            self.redraw()
            return "break"
        if self.cursor_pos <= 0 or not self.record.seq:
            return "break"
        self._push_undo()
        del self.record.seq[self.cursor_pos - 1]
        self.cursor_pos -= 1
        self.redraw()
        return "break"

    def delete_at_cursor(self) -> str:
        if self.record.locked:
            return "break"
        if self.selection is not None:
            s0, s1 = self.selection
            self._push_undo()
            del self.record.seq[s0 : s1 + 1]
            self.cursor_pos = s0
            self.selection = None
            self.redraw()
            return "break"
        if self.cursor_pos >= len(self.record.seq):
            return "break"
        self._push_undo()
        del self.record.seq[self.cursor_pos]
        self.redraw()
        return "break"

    def cut_selection(self) -> str:
        if self.record.locked:
            self.status_var.set(f"Sequence '{self.record.name}' is locked.")
            return "break"
        if self.selection is not None:
            s0, s1 = self.selection
            frag = "".join(self.record.seq[s0 : s1 + 1])
            if not frag:
                return "break"
            self.clipboard_clear()
            self.clipboard_append(frag)
            self.update()
            self._push_undo()
            del self.record.seq[s0 : s1 + 1]
            self.cursor_pos = s0
            self.selection = None
            self.redraw()
            self.status_var.set(f"Cut {len(frag)} residue(s) ({s0 + 1}..{s1 + 1}).")
            return "break"

        if 0 <= self.cursor_pos < len(self.record.seq):
            frag = self.record.seq[self.cursor_pos]
            self.clipboard_clear()
            self.clipboard_append(frag)
            self.update()
            self._push_undo()
            del self.record.seq[self.cursor_pos]
            self.redraw()
            self.status_var.set(f"Cut 1 residue at position {self.cursor_pos + 1}.")
        return "break"

    def copy_selection(self) -> str:
        if self.selection is not None:
            s0, s1 = self.selection
            frag = "".join(self.record.seq[s0 : s1 + 1])
            desc = f"{s0 + 1}..{s1 + 1}"
        elif 0 <= self.cursor_pos < len(self.record.seq):
            frag = self.record.seq[self.cursor_pos]
            desc = f"pos {self.cursor_pos + 1}"
        else:
            return "break"
        if not frag:
            return "break"
        self.clipboard_clear()
        self.clipboard_append(frag)
        self.update()
        self.status_var.set(f"Copied {len(frag)} residue(s) ({desc}) to clipboard.")
        return "break"

    def paste_at_cursor(self) -> str:
        if self.record.locked:
            self.status_var.set(f"Sequence '{self.record.name}' is locked.")
            return "break"
        try:
            clip_text = self.clipboard_get()
        except tk.TclError:
            return "break"
        if not clip_text or not clip_text.strip():
            return "break"

        lines = [
            ln.strip()
            for ln in clip_text.splitlines()
            if ln.strip() and not ln.strip().startswith(">")
        ]
        chars = [ch for ch in "".join(lines).upper() if re.match(r"^[A-Z\*\-\.]$", ch)]
        if not chars:
            return "break"

        self._push_undo()
        if self.selection is not None:
            s0, s1 = self.selection
            self.record.seq[s0 : s1 + 1] = chars
            self.cursor_pos = s0 + len(chars)
            self.selection = None
        elif self.edit_mode_var.get() == "overwrite":
            end_p = self.cursor_pos + len(chars)
            self.record.seq[self.cursor_pos : end_p] = chars
            self.cursor_pos = end_p
        else:
            self.record.seq[self.cursor_pos : self.cursor_pos] = chars
            self.cursor_pos += len(chars)
        self.redraw()
        return "break"

    # --- Annotation Creation & Editing ---

    def _register_custom_feature_type(self, new_type: str) -> None:
        clean = new_type.strip()
        if not clean:
            return
        target_list = (
            self.custom_nuc_types
            if self.seq_type_var.get() == "DNA"
            else self.custom_aa_types
        )
        if all(item.lower() != clean.lower() for item in target_list):
            target_list.append(clean)
            target_list.sort(key=lambda s: s.lower())

    def open_add_annotation_dialog(
        self,
        prefill_start: int | None = None,
        prefill_end: int | None = None,
    ) -> None:
        if prefill_start is None or prefill_end is None:
            if self.selection is not None:
                prefill_start = self.selection[0] + 1
                prefill_end = self.selection[1] + 1
            elif len(self.record.seq) > 0:
                pos_1 = min(len(self.record.seq), self.cursor_pos + 1)
                prefill_start = pos_1
                prefill_end = pos_1

        seq_type = self.seq_type_var.get()
        avail_types = (
            self.custom_nuc_types if seq_type == "DNA" else self.custom_aa_types
        )
        dlg = AnnotationDialog(
            self,
            seq_len=len(self.record.seq),
            seq_type=seq_type,
            available_types=avail_types,
            initial_start=prefill_start,
            initial_end=prefill_end,
            existing=None,
            on_add_custom_type=self._register_custom_feature_type,
        )
        self.wait_window(dlg)
        if dlg.result is not None:
            self._push_undo()
            self.record.annotations.append(dlg.result)
            self.redraw()
            self.status_var.set(
                f"Added annotation '{dlg.result.name}' ({dlg.result.label})."
            )

    def open_edit_annotation_dialog(self, ann_index: int) -> None:
        if not (0 <= ann_index < len(self.record.annotations)):
            return
        existing_ann = self.record.annotations[ann_index]
        seq_type = self.seq_type_var.get()
        avail_types = (
            self.custom_nuc_types if seq_type == "DNA" else self.custom_aa_types
        )
        dlg = AnnotationDialog(
            self,
            seq_len=len(self.record.seq),
            seq_type=seq_type,
            available_types=avail_types,
            existing=existing_ann,
            on_add_custom_type=self._register_custom_feature_type,
        )
        self.wait_window(dlg)
        if dlg.result is not None:
            self._push_undo()
            self.record.annotations[ann_index] = dlg.result
            self.redraw()
            self.status_var.set(f"Updated annotation '{dlg.result.name}'.")

    def delete_annotation(self, ann_index: int) -> None:
        if not (0 <= ann_index < len(self.record.annotations)):
            return
        self._push_undo()
        removed = self.record.annotations.pop(ann_index)
        self.redraw()
        self.status_var.set(f"Deleted annotation '{removed.name}'.")

    # --- Geometry & Rendering (Blocks of 10, Wrapped Every 50) ---

    def _base_x_on_line(self, offset_in_line: int) -> float:
        """Left X coordinate of the cell at offset_in_line within a wrapped line."""
        block_idx = offset_in_line // self.BLOCK_SIZE
        cw = getattr(self, "_eff_char_w", float(self.char_w))
        return (
            self.left_margin
            + offset_in_line * cw
            + block_idx * self.block_gap
        )

    def _assign_annotation_lanes(
        self, line_start_1: int, line_end_1: int
    ) -> list[tuple[int, SequenceAnnotation, list[tuple[int, int]]]]:
        """Assign non-overlapping horizontal lanes above a 50-nt line for non-primer annotations."""
        visible_items: list[tuple[int, SequenceAnnotation, list[tuple[int, int]], int, int]] = []
        seq_len = len(self.record.seq)
        for ann_idx, ann in enumerate(self.record.annotations):
            segs = ann.resolved_segments(seq_len)
            if not segs:
                continue
            feat_min = segs[0][0]
            feat_max = segs[-1][1]
            if feat_max < line_start_1 or feat_min > line_end_1:
                continue
            span_s = max(line_start_1, feat_min)
            span_e = min(line_end_1, feat_max)
            visible_items.append((ann_idx, ann, segs, span_s, span_e))

        lane_ends: list[int] = []
        placed: list[tuple[int, SequenceAnnotation, list[tuple[int, int]]]] = []
        for ann_idx, ann, segs, span_s, span_e in visible_items:
            chosen_lane = None
            for lane_i, last_end in enumerate(lane_ends):
                if span_s > last_end:
                    chosen_lane = lane_i
                    lane_ends[lane_i] = span_e
                    break
            if chosen_lane is None:
                chosen_lane = len(lane_ends)
                lane_ends.append(span_e)
            placed.append((chosen_lane, ann, segs, ann_idx))
        return placed

    def _draw_feature_segment_polygon(
        self,
        x0: float,
        y0: float,
        x1: float,
        y1: float,
        fill: str,
        point_left: bool,
        point_right: bool,
    ) -> None:
        mid_y = (y0 + y1) / 2.0
        tip_w = min(8.0, max(4.0, (x1 - x0) * 0.45))

        if point_left and point_right and (x1 - x0) > tip_w * 2:
            pts = [
                x0, mid_y,
                x0 + tip_w, y0,
                x1 - tip_w, y0,
                x1, mid_y,
                x1 - tip_w, y1,
                x0 + tip_w, y1,
            ]
        elif point_right and (x1 - x0) > tip_w:
            pts = [
                x0, y0,
                x1 - tip_w, y0,
                x1, mid_y,
                x1 - tip_w, y1,
                x0, y1,
            ]
        elif point_left and (x1 - x0) > tip_w:
            pts = [
                x0, mid_y,
                x0 + tip_w, y0,
                x1, y0,
                x1, y1,
                x0 + tip_w, y1,
            ]
        else:
            pts = [x0, y0, x1, y0, x1, y1, x0, y1]

        self.canvas.create_polygon(pts, fill=fill, outline=fill)

    def _draw_interblock_chevron(
        self, gap_x0: float, gap_x1: float, y0: float, y1: float, strand: str, color: str
    ) -> None:
        """Draw a sharp directional chevron between 10-nt blocks pointing in the feature direction."""
        cx = (gap_x0 + gap_x1) / 2.0
        cy = (y0 + y1) / 2.0
        half_h = max(3.5, (y1 - y0) * 0.34)
        half_w = min(3.5, max(2.0, (gap_x1 - gap_x0) * 0.28))

        if strand == "+":
            self.canvas.create_line(
                cx - half_w,
                cy - half_h,
                cx + half_w,
                cy,
                cx - half_w,
                cy + half_h,
                fill=color,
                width=2,
            )
        elif strand == "-":
            self.canvas.create_line(
                cx + half_w,
                cy - half_h,
                cx - half_w,
                cy,
                cx + half_w,
                cy + half_h,
                fill=color,
                width=2,
            )

    def _effective_residues_per_line(self) -> int:
        """Compute line width in chunks of 10 nucleotides based on current canvas width."""
        cw = self.canvas.winfo_width() if hasattr(self, "canvas") else 0
        if cw <= 80:
            return self.RESIDUES_PER_LINE
        avail_w = max(self.BLOCK_SIZE * self.char_w, cw - self.left_margin - self.right_margin - 24)
        approx_blocks = max(1, int(avail_w // (self.BLOCK_SIZE * self.char_w + self.block_gap)))
        chunk_nt = approx_blocks * self.BLOCK_SIZE
        return max(10, min(150, chunk_nt))

    def redraw(self) -> None:
        self.canvas.delete("all")
        self._line_layouts.clear()
        self._ann_hitboxes.clear()

        seq = self.record.seq
        n = len(seq)
        session_prefs = getattr(getattr(self.master, "session", None), "preferences", None)
        if session_prefs is not None:
            palette = (
                session_prefs.resolved_nuc_colors()
                if self.seq_type_var.get() == "DNA"
                else session_prefs.resolved_aa_colors()
            )
        else:
            palette = NUC_COLORS if self.seq_type_var.get() == "DNA" else AA_COLORS
        font_sz = max(8, min(14, self.seq_h - 8))
        seq_font = ("Courier New", font_sz, "bold")
        try:
            measured_w = float(tkfont.Font(root=self.canvas, font=seq_font).measure("W"))
        except Exception:
            measured_w = font_sz * 0.75
        eff_char_w = max(float(self.char_w), measured_w + 4.0, font_sz * 0.85 + 3.0)
        self._eff_char_w = eff_char_w
        ruler_font = ("TkDefaultFont", 8)
        pos_font = ("Courier New", 9, "bold")
        ann_font = ("TkDefaultFont", 8, "bold")

        def line_bx(off: int) -> float:
            blk = off // self.BLOCK_SIZE
            return self.left_margin + off * eff_char_w + blk * self.block_gap

        rpl = self._effective_residues_per_line()
        num_blocks = max(1, rpl // self.BLOCK_SIZE)
        total_lines = max(1, (n + rpl - 1) // rpl)
        if n > 0 and n % rpl == 0 and self.cursor_pos == n:
            # Allow an extra trailing line when cursor is placed right after a full line
            total_lines += 1

        content_w = (
            self.left_margin
            + rpl * eff_char_w
            + (num_blocks - 1) * self.block_gap
            + self.right_margin
        )
        cur_y = 14.0

        for line_idx in range(total_lines):
            line_start_0 = line_idx * rpl
            line_end_0 = min(n, line_start_0 + rpl)
            line_count = max(0, line_end_0 - line_start_0)
            line_start_1 = line_start_0 + 1
            line_end_1 = line_end_0

            # 1. Ruler above each sequence line (Requirement 3)
            ruler_top = cur_y
            ruler_base = ruler_top + self.ruler_h - 3
            tick_count = line_count if line_count > 0 else 1
            first_x = line_bx(0)
            last_x = line_bx(tick_count - 1) + eff_char_w
            self.canvas.create_line(
                first_x, ruler_base, last_x, ruler_base, fill="#78909c", width=1
            )

            for offset in range(line_count):
                pos_1 = line_start_0 + offset + 1
                cx = line_bx(offset) + eff_char_w / 2.0
                if pos_1 % 10 == 0:
                    tick_h = 9
                    self.canvas.create_text(
                        cx,
                        ruler_top + 6,
                        text=str(pos_1),
                        font=ruler_font,
                        fill="#263238",
                    )
                elif pos_1 % 5 == 0:
                    tick_h = 6
                else:
                    tick_h = 3
                self.canvas.create_line(
                    cx, ruler_base - tick_h, cx, ruler_base, fill="#546e7a", width=1
                )

            cur_y = ruler_top + self.ruler_h + 2

            # 2. Annotated features above the sequence (excluding primers) (Requirement 5)
            placed_anns = (
                self._assign_annotation_lanes(line_start_1, line_end_1)
                if line_count > 0
                else []
            )
            num_lanes = max((item[0] + 1 for item in placed_anns), default=0)
            tracks_top = cur_y
            if num_lanes > 0:
                for lane_i, ann, segs, ann_idx in placed_anns:
                    # Stack higher lane numbers closer to the ruler, lane 0 closest to the sequence
                    visual_row = (num_lanes - 1) - lane_i
                    ty0 = tracks_top + visual_row * (self.track_h + self.track_gap)
                    ty1 = ty0 + self.track_h

                    feat_start_1 = segs[0][0]
                    feat_end_1 = segs[-1][1]
                    feat_color = _normalize_hex(ann.color) or "#1565c0"
                    txt_color = _contrast_text_color(feat_color)

                    # Connector line across introns/gaps between segments of a multi-segment feature
                    vis_feat_s = max(line_start_1, feat_start_1)
                    vis_feat_e = min(line_end_1, feat_end_1)
                    if len(segs) > 1 and vis_feat_s <= vis_feat_e:
                        conn_x0 = line_bx(vis_feat_s - line_start_1)
                        conn_x1 = (
                            line_bx(vis_feat_e - line_start_1) + eff_char_w
                        )
                        mid_ty = (ty0 + ty1) / 2.0
                        self.canvas.create_line(
                            conn_x0,
                            mid_ty,
                            conn_x1,
                            mid_ty,
                            fill=feat_color,
                            width=2,
                            dash=(3, 2),
                        )

                    # Draw each segment (split across 10-nt block boundaries so chevrons sit in the gaps)
                    labeled_on_line = False
                    for seg_s, seg_e in segs:
                        s_clip = max(line_start_1, seg_s)
                        e_clip = min(line_end_1, seg_e)
                        if s_clip > e_clip:
                            continue

                        # Sub-slice segment by 10-nt blocks on this line
                        cur_p = s_clip
                        while cur_p <= e_clip:
                            off_s = cur_p - line_start_1
                            block_end_off = min(
                                e_clip - line_start_1,
                                ((off_s // self.BLOCK_SIZE) + 1) * self.BLOCK_SIZE - 1,
                            )
                            sub_s_1 = line_start_1 + off_s
                            sub_e_1 = line_start_1 + block_end_off

                            bx0 = line_bx(off_s)
                            bx1 = line_bx(block_end_off) + eff_char_w

                            is_true_left_end = sub_s_1 == feat_start_1
                            is_true_right_end = sub_e_1 == feat_end_1

                            self._draw_feature_segment_polygon(
                                bx0,
                                ty0,
                                bx1,
                                ty1,
                                fill=feat_color,
                                point_left=(ann.strand == "-" and is_true_left_end),
                                point_right=(ann.strand == "+" and is_true_right_end),
                            )
                            self._ann_hitboxes.append((bx0, ty0, bx1, ty1, ann_idx))

                            if not labeled_on_line and (bx1 - bx0) >= 24:
                                max_chars = max(2, int((bx1 - bx0 - 8) // 6))
                                disp_lbl = (
                                    ann.label
                                    if len(ann.label) <= max_chars
                                    else ann.label[: max(1, max_chars - 1)] + "…"
                                )
                                self.canvas.create_text(
                                    (bx0 + bx1) / 2.0,
                                    (ty0 + ty1) / 2.0,
                                    text=disp_lbl,
                                    font=ann_font,
                                    fill=txt_color,
                                )
                                labeled_on_line = True

                            cur_p = sub_e_1 + 1

                    # Draw directional chevrons between 10-nt blocks when feature spans a block gap
                    if ann.strand in ("+", "-"):
                        for b_idx in range(num_blocks - 1):
                            left_block_end_1 = line_start_1 + (b_idx + 1) * self.BLOCK_SIZE - 1
                            right_block_start_1 = left_block_end_1 + 1
                            if (
                                right_block_start_1 <= line_end_1
                                and feat_start_1 <= left_block_end_1
                                and feat_end_1 >= right_block_start_1
                            ):
                                gx0 = line_bx((b_idx + 1) * self.BLOCK_SIZE - 1) + eff_char_w
                                gx1 = line_bx((b_idx + 1) * self.BLOCK_SIZE)
                                self._draw_interblock_chevron(
                                    gx0, gx1, ty0, ty1, ann.strand, feat_color
                                )

                cur_y = tracks_top + num_lanes * (self.track_h + self.track_gap) + 2

            # 3. Sequence row with front and back base position labels (Requirements 2 & 3)
            seq_y0 = cur_y
            seq_y1 = seq_y0 + self.seq_h
            mid_seq_y = (seq_y0 + seq_y1) / 2.0

            front_pos_label = str(line_start_1) if line_count > 0 else str(n + 1)
            self.canvas.create_text(
                self.left_margin - 10,
                mid_seq_y,
                anchor=tk.E,
                text=front_pos_label,
                font=pos_font,
                fill="#37474f",
            )

            for offset in range(line_count):
                idx = line_start_0 + offset
                ch_val = seq[idx]
                x0 = line_bx(offset)
                x1 = x0 + eff_char_w

                in_sel = (
                    self.selection is not None
                    and self.selection[0] <= idx <= self.selection[1]
                )
                bg, fg = palette.get(ch_val, ("#ffffff", "#212121"))
                if in_sel:
                    bg = "#fff59d"

                self.canvas.create_rectangle(
                    x0, seq_y0, x1, seq_y1, fill=bg, outline="#eceff1"
                )
                self.canvas.create_text(
                    (x0 + x1) / 2.0,
                    mid_seq_y,
                    text=ch_val,
                    fill=fg,
                    font=seq_font,
                )

            if line_count > 0:
                back_x = line_bx(line_count - 1) + eff_char_w + 10
                self.canvas.create_text(
                    back_x,
                    mid_seq_y,
                    anchor=tk.W,
                    text=str(line_end_1),
                    font=pos_font,
                    fill="#37474f",
                )

            # Cursor rendering on this line
            is_overwrite = self.edit_mode_var.get() == "overwrite"
            if is_overwrite and n > 0:
                eff_cursor = min(n - 1, self.cursor_pos)
                if line_start_0 <= eff_cursor < line_end_0:
                    off = eff_cursor - line_start_0
                    cx0 = line_bx(off)
                    self.canvas.create_rectangle(
                        cx0, seq_y0, cx0 + eff_char_w, seq_y1, outline="#ff6d00", width=2
                    )
            else:
                if line_start_0 <= self.cursor_pos <= line_end_0:
                    off = self.cursor_pos - line_start_0
                    if off == rpl and line_idx + 1 < total_lines:
                        pass  # Drawn at start of next line
                    else:
                        caret_x = (
                            line_bx(off)
                            if off < rpl
                            else (line_bx(off - 1) + eff_char_w)
                        )
                        self.canvas.create_line(
                            caret_x,
                            seq_y0 + 1,
                            caret_x,
                            seq_y1 - 1,
                            fill="#00838f",
                            width=2,
                        )
                        self.canvas.create_line(
                            caret_x - 3,
                            seq_y0 + 1,
                            caret_x + 3,
                            seq_y0 + 1,
                            fill="#00838f",
                            width=2,
                        )
                        self.canvas.create_line(
                            caret_x - 3,
                            seq_y1 - 1,
                            caret_x + 3,
                            seq_y1 - 1,
                            fill="#00838f",
                            width=2,
                        )

            self._line_layouts.append(
                {
                    "line_idx": line_idx,
                    "start_0": line_start_0,
                    "end_0": line_end_0,
                    "seq_y0": seq_y0,
                    "seq_y1": seq_y1,
                }
            )
            cur_y = seq_y1 + self.line_bottom_pad

        self.canvas.configure(scrollregion=(0, 0, content_w, max(cur_y + 20, 200)))

        # Hover tooltip overlay
        if self._hover_tooltip is not None:
            hx, hy, tip_text = self._hover_tooltip
            est_w = len(tip_text) * 6 + 14
            est_h = 20
            tx0 = max(6, hx + 12)
            ty0 = max(6, hy + 16)
            self.canvas.create_rectangle(
                tx0,
                ty0,
                tx0 + est_w,
                ty0 + est_h,
                fill="#fffde7",
                outline="#616161",
            )
            self.canvas.create_text(
                tx0 + 6,
                ty0 + est_h / 2.0,
                anchor=tk.W,
                text=tip_text,
                font=("TkDefaultFont", 8),
                fill="#212121",
            )

        self._update_status_bar()

    def _update_status_bar(self) -> None:
        if self._hover_tooltip is not None:
            self.status_var.set(self._hover_tooltip[2])
            return
        n = len(self.record.seq)
        ug = self.record.ungapped_length
        sel_txt = ""
        if self.selection is not None:
            s0, s1 = self.selection
            sel_txt = f" | Selected: {s0 + 1}..{s1 + 1} ({s1 - s0 + 1} bp/aa)"
        self.status_var.set(
            f"{self.record.name} | Length: {n} (Ungapped: {ug}) | "
            f"Cursor: {self.cursor_pos + 1} | Mode: {self.edit_mode_var.get().upper()} | "
            f"Annotations: {len(self.record.annotations)}{sel_txt}"
        )

    def _hit_test_annotation(self, cx: float, cy: float) -> int | None:
        for x0, y0, x1, y1, ann_idx in reversed(self._ann_hitboxes):
            if x0 <= cx <= x1 and y0 <= cy <= y1:
                return ann_idx
        return None

    def _canvas_xy_to_seq_index(
        self, cx: float, cy: float, for_caret: bool = False
    ) -> int | None:
        if not self._line_layouts:
            return None
        chosen_line = None
        for lay in self._line_layouts:
            if (lay["seq_y0"] - 4) <= cy <= (lay["seq_y1"] + 6):
                chosen_line = lay
                break
        if chosen_line is None:
            return None

        start_0 = chosen_line["start_0"]
        end_0 = chosen_line["end_0"]
        count = end_0 - start_0
        if count <= 0:
            return start_0

        eff_char_w = getattr(self, "_eff_char_w", float(self.char_w))
        best_idx = start_0
        best_dist = float("inf")
        for off in range(count):
            bx0 = self._base_x_on_line(off)
            bx1 = bx0 + eff_char_w
            if bx0 <= cx <= bx1:
                if for_caret and self.edit_mode_var.get() == "insert":
                    return start_0 + off + (1 if (cx - bx0) >= eff_char_w / 2.0 else 0)
                return start_0 + off
            mid = (bx0 + bx1) / 2.0
            d = abs(cx - mid)
            if d < best_dist:
                best_dist = d
                best_idx = start_0 + off

        if for_caret and self.edit_mode_var.get() == "insert":
            last_x1 = self._base_x_on_line(count - 1) + eff_char_w
            if cx >= last_x1:
                return end_0
        return best_idx

    def _on_mouse_leave(self, _event) -> None:
        if self._hover_tooltip is not None:
            self._hover_tooltip = None
            self.redraw()

    def _on_mouse_move(self, event) -> None:
        cx = self.canvas.canvasx(event.x)
        cy = self.canvas.canvasy(event.y)
        ann_idx = self._hit_test_annotation(cx, cy)
        new_tip: tuple[int, int, str] | None = None

        if ann_idx is not None and 0 <= ann_idx < len(self.record.annotations):
            ann = self.record.annotations[ann_idx]
            segs_txt = ", ".join(f"{s}..{e}" for s, e in ann.segments)
            type_txt = f" [{ann.category}]" if ann.category else ""
            strand_txt = f" ({ann.strand})" if ann.strand else ""
            note_txt = f" — {ann.notes}" if ann.notes else ""
            new_tip = (
                int(cx),
                int(cy),
                f"{ann.name} ({ann.label}){type_txt}{strand_txt}: {segs_txt}{note_txt}",
            )
            self.canvas.configure(cursor="hand2")
        else:
            self.canvas.configure(cursor="xterm")
            seq_idx = self._canvas_xy_to_seq_index(cx, cy, for_caret=False)
            if seq_idx is not None and 0 <= seq_idx < len(self.record.seq):
                ch = self.record.seq[seq_idx]
                ug_pos = sum(
                    1 for x in self.record.seq[: seq_idx + 1] if x not in ("-", ".")
                )
                new_tip = (
                    int(cx),
                    int(cy),
                    f"Pos: {seq_idx + 1} (Ungapped: {ug_pos}) | Residue: {ch}",
                )

        if new_tip != self._hover_tooltip:
            self._hover_tooltip = new_tip
            self.redraw()

    def _on_mouse_down(self, event) -> None:
        self.canvas.focus_set()
        cx = self.canvas.canvasx(event.x)
        cy = self.canvas.canvasy(event.y)

        ann_idx = self._hit_test_annotation(cx, cy)
        if ann_idx is not None:
            return

        seq_idx = self._canvas_xy_to_seq_index(cx, cy, for_caret=False)
        if seq_idx is None:
            return

        shift_held = bool(event.state & 0x0001)
        n = len(self.record.seq)
        if shift_held and n > 0:
            anchor = min(n - 1, self.cursor_pos)
            target = min(n - 1, seq_idx)
            self.selection = (min(anchor, target), max(anchor, target))
            self.cursor_pos = target
        else:
            caret_idx = self._canvas_xy_to_seq_index(cx, cy, for_caret=True)
            self.cursor_pos = caret_idx if caret_idx is not None else seq_idx
            self.selection = None
            self._drag_anchor = min(n - 1, seq_idx) if n > 0 else None
        self.redraw()

    def _on_mouse_drag(self, event) -> None:
        if self._drag_anchor is None or not self.record.seq:
            return
        cx = self.canvas.canvasx(event.x)
        cy = self.canvas.canvasy(event.y)
        seq_idx = self._canvas_xy_to_seq_index(cx, cy, for_caret=False)
        if seq_idx is None:
            return
        n = len(self.record.seq)
        clamped = max(0, min(n - 1, seq_idx))
        if clamped != self._drag_anchor or self.selection is not None:
            self.cursor_pos = clamped
            self.selection = (min(self._drag_anchor, clamped), max(self._drag_anchor, clamped))
            self.redraw()

    def _on_mouse_up(self, _event) -> None:
        self._drag_anchor = None

    def _on_double_click(self, event) -> None:
        cx = self.canvas.canvasx(event.x)
        cy = self.canvas.canvasy(event.y)
        ann_idx = self._hit_test_annotation(cx, cy)
        if ann_idx is not None:
            self.open_edit_annotation_dialog(ann_idx)

    def _on_right_click(self, event) -> None:
        cx = self.canvas.canvasx(event.x)
        cy = self.canvas.canvasy(event.y)
        ann_idx = self._hit_test_annotation(cx, cy)

        menu = tk.Menu(self, tearoff=0)
        if self.selection is not None:
            s0, s1 = self.selection
            menu.add_command(
                label=f"Add Annotation ({s0 + 1}..{s1 + 1})...",
                command=lambda a=s0 + 1, b=s1 + 1: self.open_add_annotation_dialog(a, b),
            )
        else:
            clicked_idx = self._canvas_xy_to_seq_index(cx, cy, for_caret=False)
            pos_1 = (
                (clicked_idx + 1)
                if clicked_idx is not None
                else min(max(1, len(self.record.seq)), self.cursor_pos + 1)
            )
            menu.add_command(
                label="Add Annotation...",
                command=lambda p=pos_1: self.open_add_annotation_dialog(p, p),
            )

        if ann_idx is not None and 0 <= ann_idx < len(self.record.annotations):
            ann = self.record.annotations[ann_idx]
            menu.add_separator()
            menu.add_command(
                label=f"Select Feature Sequence '{ann.label}'",
                command=lambda idx=ann_idx: self.select_feature_sequence(idx),
            )
            menu.add_command(
                label=f"Edit Annotation '{ann.label}'...",
                command=lambda idx=ann_idx: self.open_edit_annotation_dialog(idx),
            )
            menu.add_command(
                label=f"Delete Annotation '{ann.label}'",
                command=lambda idx=ann_idx: self.delete_annotation(idx),
            )

        menu.add_separator()
        menu.add_command(label="Cut", command=self.cut_selection)
        menu.add_command(label="Copy", command=self.copy_selection)
        menu.add_command(label="Paste", command=self.paste_at_cursor)
        menu.add_command(label="Delete", command=self.delete_at_cursor)

        try:
            menu.tk_popup(event.x_root, event.y_root)
        finally:
            menu.grab_release()

    def _on_seq_name_changed(self, *_args) -> None:
        cleaned = self.seq_name_var.get().strip()
        if cleaned:
            self.record.name = cleaned
            self.title(f"PyBioEdit — Sequence Editor: {self.record.name}")

    def select_feature_sequence(self, ann_index: int) -> None:
        """Select the sequence range corresponding to annotation `ann_index`."""
        if not (0 <= ann_index < len(self.record.annotations)):
            return
        ann = self.record.annotations[ann_index]
        n = len(self.record.seq)
        if n <= 0:
            return
        segs = ann.resolved_segments(n)
        if segs:
            s0 = max(0, min(n - 1, segs[0][0] - 1))
            s1 = max(s0, min(n - 1, segs[-1][1] - 1))
        else:
            s0 = max(0, min(n - 1, ann.start - 1))
            s1 = max(s0, min(n - 1, ann.end - 1))
        self.selection = (s0, s1)
        self.cursor_pos = s0
        self.redraw()
        self.status_var.set(f"Selected feature '{ann.label}' ({s0 + 1}..{s1 + 1}).")

    def open_features_list_window(self) -> tk.Toplevel:
        """Open a separate window listing all annotated features with Add and Delete actions."""
        win = tk.Toplevel(self)
        win.title(f"PyBioEdit — Annotated Features: {self.record.name}")
        win.geometry("680x360")
        win.transient(self)

        cols = ("#", "Label", "Name", "Category", "Strand", "Start", "End")
        tree = ttk.Treeview(win, columns=cols, show="headings", selectmode="extended")
        widths = (42, 130, 140, 110, 65, 75, 75)
        for col, w in zip(cols, widths):
            tree.heading(col, text=col)
            tree.column(col, width=w, anchor=tk.W)
        tree.pack(side=tk.TOP, fill=tk.BOTH, expand=True, padx=10, pady=(10, 6))

        def _refresh_tree() -> None:
            for item in tree.get_children():
                tree.delete(item)
            for idx, a in enumerate(self.record.annotations):
                tree.insert(
                    "",
                    tk.END,
                    iid=str(idx),
                    values=(
                        idx + 1,
                        a.label,
                        a.name,
                        a.category,
                        a.strand or ".",
                        a.start,
                        a.end,
                    ),
                )

        def _on_add_feature() -> None:
            before_count = len(self.record.annotations)
            self.open_add_annotation_dialog()
            if len(self.record.annotations) != before_count:
                _refresh_tree()

        def _on_delete_selected() -> None:
            sel = sorted((int(i) for i in tree.selection()), reverse=True)
            if not sel:
                return
            for idx in sel:
                if 0 <= idx < len(self.record.annotations):
                    self.delete_annotation(idx)
            _refresh_tree()

        btn_bar = ttk.Frame(win, padding=(10, 6))
        btn_bar.pack(side=tk.BOTTOM, fill=tk.X)
        ttk.Button(btn_bar, text="Add Feature...", command=_on_add_feature).pack(
            side=tk.LEFT, padx=(0, 8)
        )
        ttk.Button(btn_bar, text="Delete Selected", command=_on_delete_selected).pack(
            side=tk.LEFT, padx=(0, 8)
        )
        ttk.Button(btn_bar, text="Close", command=win.destroy).pack(side=tk.RIGHT)

        _refresh_tree()
        return win

    def close_and_apply(self) -> None:
        """Close the sequence editor window and propagate updated sequence & annotations to alignment."""
        if self._closed:
            return
        self._closed = True
        if self.on_close_callback is not None:
            self.on_close_callback(self.record.clone())
        self.destroy()