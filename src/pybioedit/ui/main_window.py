"""Multi-window virtualized sequence alignment editor with block selection, six-frame ORF, and GenBank I/O."""

from __future__ import annotations

import os
import re
import threading
import time
import tkinter as tk
import tkinter.font as tkfont
from tkinter import filedialog, messagebox, ttk

from ..aligners import find_aligner_executable, get_external_bin_dir, run_cli_aligner
from ..config.keybindings import DEFAULT_KEYBINDINGS, format_shortcut_display
from .tk_hidpi import apply_hidpi_scaling
from ..config.preferences import UserPreferences, load_preferences
from ..controllers import AlignmentController
from ..io.alignment_io import (
    format_fasta,
    parse_sequences,
    render_alignment_svg,
)
from ..io.registry import read_sequence_file, write_sequence_file
from ..io.trace_io import build_demo_chromatogram, load_chromatogram_file
from ..models import (
    OrfResult,
    SequenceRecord,
    compute_consensus,
    compute_shannon_entropy,
    find_six_frame_orfs,
)
from ..models import SequenceAnnotation
from ..tools import create_default_tool_registry
from .contig_dialog import ContigAssemblyDialog
from .plasmid_map_window import PlasmidMapWindow
from .toolbar_icons import CompactToolbarManager
from .sequence_print_window import SequencePrintExportWindow
from .preferences_dialog import PreferencesDialog
from .seq_editor_window import SequenceEditorWindow
from .primer3_dialog import Primer3OptionsDialog
from .tool_dialogs import ToolJobRunnerDialog, ToolParameterDialog
from .trace_window import ChromatogramWindow

_NUC_ALPHABET = set("ACGTURYSWKMBDHVN-.")
_VALID_START_CHARS = set("ACGTURYSWKMBDHVN")


class SixFrameOptionsDialog(tk.Toplevel):
    """Modal input dialog configuring initiation codon and minimum length for 6-frame translation."""

    def __init__(self, parent: tk.Misc, seq_name: str):
        super().__init__(parent)
        self.title(f"Sorted Six Frame Translation — {seq_name}")
        self.resizable(False, False)
        self.transient(parent)
        self.grab_set()

        self.result: tuple[str, str, int] | None = None
        self.init_mode_var = tk.StringVar(value="ATG")
        self.custom_codon_var = tk.StringVar(value="")
        self.min_len_var = tk.StringVar(value="200")

        outer = ttk.Frame(self, padding=14)
        outer.pack(fill=tk.BOTH, expand=True)

        ttk.Label(
            outer,
            text=f"Sequence: {seq_name}",
            font=("TkDefaultFont", 9, "bold"),
        ).grid(row=0, column=0, columnspan=2, sticky=tk.W, pady=(0, 8))

        ttk.Label(outer, text="Initiation Codon:").grid(
            row=1, column=0, sticky=tk.W, pady=4, padx=(0, 10)
        )
        self._init_cb = ttk.Combobox(
            outer,
            textvariable=self.init_mode_var,
            values=["Any", "ATG", "Other"],
            width=12,
            state="readonly",
        )
        self._init_cb.grid(row=1, column=1, sticky=tk.W, pady=4)
        self._init_cb.bind("<<ComboboxSelected>>", self._on_mode_changed)

        ttk.Label(outer, text="Other Initiation Codon (3 nt):").grid(
            row=2, column=0, sticky=tk.W, pady=4, padx=(0, 10)
        )
        self._custom_entry = ttk.Entry(
            outer,
            textvariable=self.custom_codon_var,
            width=10,
            state=tk.DISABLED,
        )
        self._custom_entry.grid(row=2, column=1, sticky=tk.W, pady=4)

        ttk.Label(outer, text="Minimal Reading Frame Size (nt):").grid(
            row=3, column=0, sticky=tk.W, pady=4, padx=(0, 10)
        )
        self._min_entry = ttk.Entry(outer, textvariable=self.min_len_var, width=10)
        self._min_entry.grid(row=3, column=1, sticky=tk.W, pady=4)

        btn_row = ttk.Frame(outer)
        btn_row.grid(row=4, column=0, columnspan=2, sticky=tk.E, pady=(12, 0))
        ttk.Button(btn_row, text="Cancel", width=10, command=self._on_cancel).pack(
            side=tk.RIGHT, padx=(6, 0)
        )
        ttk.Button(btn_row, text="Find ORFs", width=12, command=self._on_ok).pack(
            side=tk.RIGHT
        )

        self.protocol("WM_DELETE_WINDOW", self._on_cancel)
        self.bind("<Return>", lambda _e: self._on_ok())
        self.bind("<Escape>", lambda _e: self._on_cancel())
        self.update_idletasks()
        self._center_over_parent(parent)
        self._init_cb.focus_set()

    def _center_over_parent(self, parent: tk.Misc) -> None:
        try:
            px, py = parent.winfo_rootx(), parent.winfo_rooty()
            pw, ph = parent.winfo_width(), parent.winfo_height()
            w, h = self.winfo_width(), self.winfo_height()
            self.geometry(f"+{max(20, px + (pw - w) // 2)}+{max(20, py + (ph - h) // 2)}")
        except tk.TclError:
            pass

    def _on_mode_changed(self, _event=None) -> None:
        is_other = self.init_mode_var.get() == "Other"
        self._custom_entry.configure(state=tk.NORMAL if is_other else tk.DISABLED)
        if is_other:
            self._custom_entry.focus_set()

    def _on_ok(self) -> None:
        mode = self.init_mode_var.get().strip()
        custom = self.custom_codon_var.get().strip().upper().replace("U", "T")
        if mode == "Other":
            if len(custom) != 3 or any(ch not in _VALID_START_CHARS for ch in custom):
                messagebox.showwarning(
                    "Invalid Initiation Codon",
                    "Please enter a valid 3-nucleotide initiation codon (e.g., GTG, TTG, CTG).",
                    parent=self,
                )
                self._custom_entry.focus_set()
                return

        try:
            min_nt = int(self.min_len_var.get().strip())
        except ValueError:
            messagebox.showwarning(
                "Invalid Size",
                "Minimal reading frame size must be an integer (in nucleotides).",
                parent=self,
            )
            self._min_entry.focus_set()
            return

        if min_nt < 3:
            messagebox.showwarning(
                "Invalid Size",
                "Minimal reading frame size must be at least 3 nucleotides.",
                parent=self,
            )
            self._min_entry.focus_set()
            return

        self.result = (mode, custom, min_nt)
        self.destroy()

    def _on_cancel(self) -> None:
        self.result = None
        self.destroy()


class SortedSixFrameWindow(tk.Toplevel):
    """Results window displaying sorted six-frame ORFs with clipboard copy and alignment export."""

    EXPORT_PROTEIN_NEW = "Protein (Translation) -> New Alignment"
    EXPORT_ORF_ORIG = "ORF Nucleic Acid -> Original Alignment"
    EXPORT_ORF_NEW = "ORF Nucleic Acid -> New Alignment"

    def __init__(
        self,
        source_window: PyBioEditWindow,
        source_record_name: str,
        orfs: list[OrfResult],
        init_label: str,
        min_nt: int,
    ):
        super().__init__(source_window)
        self.source_window = source_window
        self.source_record_name = source_record_name
        self.orfs = list(orfs)

        self.title(
            f"Sorted Six Frame Translation — {source_record_name} ({len(self.orfs)} ORFs)"
        )
        self.geometry("1040x540")
        self.minsize(820, 380)

        top = ttk.Frame(self, padding=(10, 8))
        top.pack(side=tk.TOP, fill=tk.X)

        ttk.Label(
            top,
            text=(
                f"Source: {source_record_name}  |  Initiation: {init_label}  |  "
                f"Min Length: {min_nt} nt  |  Found: {len(self.orfs)} reading frame(s)"
            ),
            font=("TkDefaultFont", 9, "bold"),
        ).pack(side=tk.LEFT)

        # Export controls bar
        exp_bar = ttk.Frame(self, padding=(10, 4))
        exp_bar.pack(side=tk.TOP, fill=tk.X)

        ttk.Button(
            exp_bar,
            text="Copy Translation (Ctrl+C)",
            command=self.copy_selected_protein,
        ).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Button(
            exp_bar,
            text="Copy ORF Nucleic Acid (Ctrl+Shift+C)",
            command=self.copy_selected_orf_dna,
        ).pack(side=tk.LEFT, padx=(0, 14))

        ttk.Label(exp_bar, text="Export:").pack(side=tk.LEFT, padx=(0, 4))
        self.export_choice_var = tk.StringVar(value=self.EXPORT_PROTEIN_NEW)
        self._export_cb = ttk.Combobox(
            exp_bar,
            textvariable=self.export_choice_var,
            values=[
                self.EXPORT_PROTEIN_NEW,
                self.EXPORT_ORF_ORIG,
                self.EXPORT_ORF_NEW,
            ],
            width=36,
            state="readonly",
        )
        self._export_cb.pack(side=tk.LEFT, padx=(0, 6))
        ttk.Button(
            exp_bar,
            text="Export",
            width=10,
            command=self.execute_export,
        ).pack(side=tk.LEFT)

        # Tabulated ORFs ordered by descending length
        table_frame = ttk.Frame(self, padding=(10, 6))
        table_frame.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        cols = ("rank", "frame", "strand", "start", "end", "nt_len", "aa_len", "stop", "protein")
        self.tree = ttk.Treeview(
            table_frame, columns=cols, show="headings", selectmode="extended"
        )
        self.tree.heading("rank", text="#")
        self.tree.heading("frame", text="Frame")
        self.tree.heading("strand", text="Strand")
        self.tree.heading("start", text="Start")
        self.tree.heading("end", text="End")
        self.tree.heading("nt_len", text="Length (nt)")
        self.tree.heading("aa_len", text="Length (aa)")
        self.tree.heading("stop", text="Stop Terminated")
        self.tree.heading("protein", text="Protein Sequence (Translation)")

        self.tree.column("rank", width=44, anchor=tk.CENTER, stretch=False)
        self.tree.column("frame", width=58, anchor=tk.CENTER, stretch=False)
        self.tree.column("strand", width=56, anchor=tk.CENTER, stretch=False)
        self.tree.column("start", width=72, anchor=tk.E, stretch=False)
        self.tree.column("end", width=72, anchor=tk.E, stretch=False)
        self.tree.column("nt_len", width=88, anchor=tk.E, stretch=False)
        self.tree.column("aa_len", width=88, anchor=tk.E, stretch=False)
        self.tree.column("stop", width=116, anchor=tk.CENTER, stretch=False)
        self.tree.column("protein", width=420, anchor=tk.W, stretch=True)

        vbar = ttk.Scrollbar(table_frame, orient=tk.VERTICAL, command=self.tree.yview)
        hbar = ttk.Scrollbar(table_frame, orient=tk.HORIZONTAL, command=self.tree.xview)
        self.tree.configure(yscrollcommand=vbar.set, xscrollcommand=hbar.set)

        self.tree.grid(row=0, column=0, sticky="nsew")
        vbar.grid(row=0, column=1, sticky="ns")
        hbar.grid(row=1, column=0, sticky="ew")
        table_frame.rowconfigure(0, weight=1)
        table_frame.columnconfigure(0, weight=1)

        for idx, orf in enumerate(self.orfs, start=1):
            self.tree.insert(
                "",
                tk.END,
                iid=str(idx - 1),
                values=(
                    idx,
                    orf.frame_label,
                    orf.strand,
                    orf.start_pos,
                    orf.end_pos,
                    orf.nt_length,
                    orf.aa_length,
                    "Yes" if orf.has_stop else "No",
                    orf.aa_seq,
                ),
            )

        if self.orfs:
            self.tree.selection_set("0")
            self.tree.focus("0")

        self.status_var = tk.StringVar(
            value="Select rows: Ctrl+C copies Protein (Translation), Ctrl+Shift+C copies ORF Nucleic Acid."
        )
        ttk.Label(
            self, textvariable=self.status_var, relief=tk.SUNKEN, anchor=tk.W, padding=(8, 3)
        ).pack(side=tk.BOTTOM, fill=tk.X)

        self.tree.bind("<Control-c>", lambda _e: self.copy_selected_protein())
        self.tree.bind("<Control-C>", lambda _e: self.copy_selected_protein())
        self.tree.bind("<Control-Shift-C>", lambda _e: self.copy_selected_orf_dna())
        self.tree.bind("<Control-Shift-c>", lambda _e: self.copy_selected_orf_dna())
        self.tree.bind("<Control-a>", lambda _e: self._select_all())
        self.tree.focus_set()

    def _select_all(self) -> str:
        self.tree.selection_set(self.tree.get_children())
        return "break"

    def _selected_orfs(self, fallback_to_all: bool = False) -> list[OrfResult]:
        sel = self.tree.selection()
        if sel:
            indices = sorted(int(iid) for iid in sel if iid.isdigit())
            return [self.orfs[i] for i in indices if 0 <= i < len(self.orfs)]
        if fallback_to_all:
            return list(self.orfs)
        return []

    def _orf_record_name(self, orf: OrfResult, suffix: str) -> str:
        return (
            f"{self.source_record_name}_{suffix}_{orf.frame_label}_"
            f"{orf.start_pos}_{orf.end_pos}"
        )

    def _orf_record_desc(self, orf: OrfResult, seq_kind: str) -> str:
        stop_txt = "stop-terminated" if orf.has_stop else "no-stop"
        return (
            f"{seq_kind} frame={orf.frame_label} strand={orf.strand} "
            f"pos={orf.start_pos}..{orf.end_pos} ({orf.nt_length} nt, {orf.aa_length} aa, {stop_txt})"
        )

    def copy_selected_protein(self) -> str:
        chosen = self._selected_orfs(fallback_to_all=False)
        if not chosen:
            self.status_var.set("No reading frame selected to copy.")
            return "break"
        if len(chosen) == 1:
            text = chosen[0].aa_seq
        else:
            recs = [
                SequenceRecord.from_str(
                    self._orf_record_name(o, "AA"),
                    o.aa_seq,
                    self._orf_record_desc(o, "Translation"),
                )
                for o in chosen
            ]
            text = format_fasta(recs).strip()
        self.clipboard_clear()
        self.clipboard_append(text)
        self.update()
        self.status_var.set(
            f"Copied {len(chosen)} protein translation(s) to clipboard."
        )
        return "break"

    def copy_selected_orf_dna(self) -> str:
        chosen = self._selected_orfs(fallback_to_all=False)
        if not chosen:
            self.status_var.set("No reading frame selected to copy.")
            return "break"
        if len(chosen) == 1:
            text = chosen[0].nt_seq
        else:
            recs = [
                SequenceRecord.from_str(
                    self._orf_record_name(o, "ORF"),
                    o.nt_seq,
                    self._orf_record_desc(o, "ORF"),
                )
                for o in chosen
            ]
            text = format_fasta(recs).strip()
        self.clipboard_clear()
        self.clipboard_append(text)
        self.update()
        self.status_var.set(
            f"Copied {len(chosen)} ORF nucleic acid sequence(s) to clipboard."
        )
        return "break"

    def execute_export(self) -> None:
        chosen = self._selected_orfs(fallback_to_all=True)
        if not chosen:
            messagebox.showinfo("Export ORFs", "No reading frames available to export.", parent=self)
            return

        choice = self.export_choice_var.get()
        session = self.source_window.session

        if choice == self.EXPORT_PROTEIN_NEW:
            records = []
            for orf in chosen:
                rec = SequenceRecord.from_str(
                    self._orf_record_name(orf, "AA"),
                    orf.aa_seq,
                    self._orf_record_desc(orf, "Translation"),
                )
                rec.is_toggled_protein = True
                records.append(rec)
            target_win = session.new_window(records=records, current_file=None, load_demo=False)
            target_win.seq_type_var.set("AA")
            target_win.redraw()
            target_win.status_var.set(
                f"Exported {len(records)} protein translation(s) from {self.source_record_name}."
            )
            self._focus_window(target_win)

        elif choice == self.EXPORT_ORF_NEW:
            records = [
                SequenceRecord.from_str(
                    self._orf_record_name(orf, "ORF"),
                    orf.nt_seq,
                    self._orf_record_desc(orf, "ORF"),
                )
                for orf in chosen
            ]
            target_win = session.new_window(records=records, current_file=None, load_demo=False)
            target_win.seq_type_var.set("DNA")
            target_win.redraw()
            target_win.status_var.set(
                f"Exported {len(records)} ORF nucleic acid sequence(s) from {self.source_record_name}."
            )
            self._focus_window(target_win)

        elif choice == self.EXPORT_ORF_ORIG:
            records = [
                SequenceRecord.from_str(
                    self._orf_record_name(orf, "ORF"),
                    orf.nt_seq,
                    self._orf_record_desc(orf, "ORF"),
                )
                for orf in chosen
            ]
            if self.source_window.winfo_exists():
                self.source_window.append_records(records)
                self._focus_window(self.source_window)
            else:
                target_win = session.new_window(records=records, current_file=None, load_demo=False)
                target_win.seq_type_var.set("DNA")
                target_win.redraw()
                self._focus_window(target_win)

    @staticmethod
    def _focus_window(win: tk.Toplevel) -> None:
        try:
            win.deiconify()
            win.lift()
            win.focus_force()
        except tk.TclError:
            pass


class PyBioEditSession:
    """Shared application controller managing multiple alignment windows and rich clipboard state."""

    def __init__(
        self,
        root: tk.Tk | None = None,
        preferences: UserPreferences | None = None,
    ):
        if root is None:
            self.root = tk.Tk()
            self.root.withdraw()
            self._owns_root = True
        else:
            self.root = root
            self._owns_root = False

        self.preferences: UserPreferences = (
            preferences.clone() if preferences is not None else load_preferences()
        )
        apply_hidpi_scaling(self.root, ui_scale=self.preferences.ui_scale, auto_hidpi=self.preferences.auto_hidpi)
        self.tool_registry = create_default_tool_registry()
        self.windows: list[PyBioEditWindow] = []
        self._clipboard_records: list[SequenceRecord] = []
        self._clipboard_fasta: str = ""

    def apply_preferences(self, prefs: UserPreferences) -> None:
        """Update active session preferences and refresh all open alignment windows."""
        self.preferences = prefs.clone()
        apply_hidpi_scaling(self.root, ui_scale=self.preferences.ui_scale, auto_hidpi=self.preferences.auto_hidpi)
        for win in list(self.windows):
            if win.winfo_exists():
                win.apply_preferences(self.preferences)

    def new_window(
        self,
        records: list[SequenceRecord] | None = None,
        current_file: str | None = None,
        load_demo: bool = False,
    ) -> PyBioEditWindow:
        win = PyBioEditWindow(
            self,
            records=records,
            current_file=current_file,
            load_demo=load_demo,
        )
        self.windows.append(win)
        return win

    def unregister_window(self, win: PyBioEditWindow) -> None:
        if win in self.windows:
            self.windows.remove(win)
        if not self.windows and self._owns_root:
            self.root.quit()

    def copy_records_to_clipboard(
        self, records: list[SequenceRecord], widget: tk.Misc
    ) -> str:
        """Store deep-cloned SequenceRecords (with annotations) and write FASTA to OS clipboard."""
        cloned = [r.clone() for r in records]
        fasta_text = format_fasta(cloned)
        self._clipboard_records = cloned
        self._clipboard_fasta = fasta_text.strip()

        widget.clipboard_clear()
        widget.clipboard_append(fasta_text)
        widget.update()
        return fasta_text

    def get_records_from_clipboard(self, widget: tk.Misc) -> list[SequenceRecord]:
        """Return deep-cloned records with annotations if clipboard matches internal copy, else parse."""
        try:
            clip_text = widget.clipboard_get()
        except tk.TclError:
            clip_text = ""

        if self._clipboard_records and clip_text.strip() == self._clipboard_fasta:
            return [r.clone() for r in self._clipboard_records]

        if clip_text.strip():
            return parse_sequences(clip_text)
        return []

    def mainloop(self) -> None:
        self.root.mainloop()


class PyBioEditWindow(tk.Toplevel):
    """Independent alignment editor window supporting insert/overwrite editing, block selection, and GenBank I/O."""

    def __init__(
        self,
        session: PyBioEditSession,
        records: list[SequenceRecord] | None = None,
        current_file: str | None = None,
        load_demo: bool = False,
    ):
        super().__init__(session.root)
        self.session = session
        self.current_file: str | None = current_file
        self.geometry("1260x740")
        self.minsize(940, 520)
        self.protocol("WM_DELETE_WINDOW", self.close_window)

        self.records: list[SequenceRecord] = (
            [r.clone() for r in records] if records is not None else []
        )
        self.controller = AlignmentController(records=self.records)
        self.records = self.controller.records
        self.undo_stack = self.controller.undo_stack
        self.redo_stack = self.controller.redo_stack

        prefs = self.session.preferences
        self._font_zoom_offset = 0
        self.cell_w = prefs.default_cell_w
        self.cell_h = prefs.default_cell_h
        self.name_col_w = 210
        self.header_h = 46
        self._splitter_hit_px = 5
        self._resizing_name_pane = False
        self._hovering_splitter = False

        self.cursor_row = 0
        self.cursor_col = 0
        self.selected_rows: set[int] = set()
        self._explicitly_deselected: bool = False
        self.selection_anchor: int = 0
        self.reference_row: int | None = None
        self.drag_origin: tuple[int, int] | None = None

        # Rectangular block / column selection: (row_start, row_end, col_start, col_end) inclusive
        self.block_selection: tuple[int, int, int, int] | None = None
        self._block_drag_anchor: tuple[int, int] | None = None
        self._col_header_drag_anchor: int | None = None

        # Floating tooltip state: (x_px, y_px, text)
        self._hover_tooltip: tuple[int, int, str] | None = None

        # Inline sequence name editing state (triggered by two consecutive clicks, not double-click)
        self._last_name_click_row: int | None = None
        self._last_name_click_time: float = 0.0
        self._rename_entry: tk.Entry | None = None
        self._rename_window_id: int | None = None
        self._rename_row: int | None = None

        # Sequence row reordering by dragging in the sequence name pane
        self._name_drag_start_row: int | None = None
        self._name_drag_target_row: int | None = None
        self._name_drag_start_y: int = 0
        self._name_drag_active: bool = False

        initial_seq_type = (
            "AA"
            if (self.records and all(r.is_toggled_protein for r in self.records))
            else "DNA"
        )
        self.mode_var = tk.StringVar(value="edit")
        self.edit_mode_var = tk.StringVar(value="insert")
        self.seq_type_var = tk.StringVar(value=initial_seq_type)
        self.shade_var = tk.StringVar(value=prefs.default_shade_mode)
        self.threshold_var = tk.DoubleVar(value=prefs.consensus_threshold)
        self._active_bound_shortcuts: list[str] = []

        self._build_menu()
        self._build_toolbar()
        self._build_workspace()
        self._bind_shortcuts()

        if load_demo and not self.records:
            self._load_demo_alignment()
        elif self.records:
            self.selected_rows = {0}

        self._update_window_title()
        self.redraw()

    def _normalized_shade_mode(self) -> str:
        val = self.shade_var.get().strip().lower()
        if val == "identity":
            return "identity"
        if val.startswith("dot"):
            return "dots"
        return "color"

    def _is_nucleic_acid_record(self, rec: SequenceRecord) -> bool:
        if rec.is_toggled_protein:
            return False
        residues = [ch for ch in rec.seq if ch not in ("-", ".", " ")]
        if not residues:
            return self.seq_type_var.get() == "DNA"
        if any(ch not in _NUC_ALPHABET for ch in residues):
            return False
        if self.seq_type_var.get() == "DNA":
            return True
        core_nuc = sum(1 for ch in residues if ch in ("A", "C", "G", "T", "U", "N"))
        return (core_nuc / len(residues)) >= 0.75

    def _update_window_title(self) -> None:
        if self.current_file:
            label = os.path.basename(self.current_file)
        elif self.records:
            label = f"Untitled ({len(self.records)} seqs)"
        else:
            label = "Untitled Alignment"
        self.title(f"PyBioEdit — {label}")

    def close_window(self) -> None:
        self._cancel_inline_rename(redraw=False)
        self.destroy()
        self.session.unregister_window(self)

    def _accel(self, action_id: str) -> str:
        kb = self.session.preferences.keybindings
        seq = kb.get(action_id, DEFAULT_KEYBINDINGS.get(action_id, ""))
        return format_shortcut_display(seq) if seq else ""

    def _build_menu(self) -> None:
        menubar = tk.Menu(self)

        file_m = tk.Menu(menubar, tearoff=0)
        file_m.add_command(
            label="New Empty Alignment (New Window)",
            command=self.new_alignment,
            accelerator=self._accel("file.new_alignment"),
        )
        file_m.add_command(
            label="Open Alignment / Sequence (New Window)...",
            command=self.open_file,
            accelerator=self._accel("file.open"),
        )
        file_m.add_command(
            label="Open Sanger Chromatogram (.ab1 / .scf)...",
            command=self.open_chromatogram_dialog,
        )
        file_m.add_command(
            label="Open Demo Sanger Trace",
            command=lambda: ChromatogramWindow(self, build_demo_chromatogram()),
        )
        file_m.add_separator()
        file_m.add_command(
            label="Import Sequences into Current Window...", command=self.import_file
        )
        file_m.add_separator()
        file_m.add_command(
            label="Save", command=self.save_file, accelerator=self._accel("file.save")
        )
        file_m.add_command(
            label="Save As (FASTA / GenBank / SnapGene / EMBL / Clustal)...",
            command=self.save_file_as,
        )
        file_m.add_command(label="Export Publication SVG...", command=self.export_svg)
        file_m.add_separator()
        file_m.add_command(
            label="Close Window",
            command=self.close_window,
            accelerator=self._accel("file.close_window"),
        )
        menubar.add_cascade(label="File", menu=file_m)

        edit_m = tk.Menu(menubar, tearoff=0)
        edit_m.add_command(label="Undo", command=self.undo, accelerator=self._accel("edit.undo"))
        edit_m.add_command(label="Redo", command=self.redo, accelerator=self._accel("edit.redo"))
        edit_m.add_separator()
        edit_m.add_command(
            label="Cut",
            command=self.cut_fragment,
            accelerator=self._accel("edit.cut_fragment"),
        )
        edit_m.add_command(
            label="Copy",
            command=self.copy_fragment,
            accelerator=self._accel("edit.copy_fragment"),
        )
        edit_m.add_command(
            label="Paste",
            command=self.paste_fragment,
            accelerator=self._accel("edit.paste_fragment"),
        )
        edit_m.add_separator()
        edit_m.add_command(
            label="Cut Selected Sequence(s)",
            command=self.cut_selected_sequences,
            accelerator=self._accel("edit.cut_sequences"),
        )
        edit_m.add_command(
            label="Copy Selected Sequence(s)",
            command=self.copy_selected_sequences,
            accelerator=self._accel("edit.copy_sequences"),
        )
        edit_m.add_command(
            label="Paste Sequence(s)",
            command=self.paste_sequences,
            accelerator=self._accel("edit.paste_sequences"),
        )
        edit_m.add_command(
            label="Select All Sequences",
            command=self.select_all_sequences,
            accelerator=self._accel("edit.select_all"),
        )
        edit_m.add_separator()
        edit_m.add_command(
            label="Toggle Insert / Overwrite Mode",
            command=self.toggle_edit_mode,
            accelerator=self._accel("edit.toggle_edit_mode"),
        )
        edit_m.add_command(
            label="Insert Gap at Cursor / Selection", command=self.insert_gap, accelerator="Space"
        )
        edit_m.add_command(
            label="Delete Character / Selection",
            command=self.delete_forward,
            accelerator="Del",
        )
        edit_m.add_command(label="Strip All-Gap Columns", command=self.strip_all_gap_columns)
        edit_m.add_command(label="Pad All Sequences to Equal Length", command=self.pad_sequences)
        edit_m.add_separator()
        edit_m.add_command(
            label="Toggle Lock Selected Sequence",
            command=self.toggle_lock_row,
            accelerator=self._accel("edit.toggle_lock"),
        )
        edit_m.add_command(label="Rename Selected Sequence", command=self.rename_selected_seq)
        edit_m.add_command(
            label="Delete Selected Sequence(s)",
            command=self.delete_selected_seq,
            accelerator=self._accel("edit.delete_sequences"),
        )
        edit_m.add_separator()
        edit_m.add_command(
            label="Preferences...",
            command=self.open_preferences,
            accelerator=self._accel("edit.preferences"),
        )
        menubar.add_cascade(label="Edit", menu=edit_m)

        seq_m = tk.Menu(menubar, tearoff=0)
        seq_m.add_command(
            label="New Sequence",
            command=self.new_sequence,
            accelerator=self._accel("seq.new_sequence"),
        )
        seq_m.add_command(
            label="Edit",
            command=self.open_sequence_editor,
            accelerator=self._accel("seq.edit_sequence"),
        )
        seq_m.add_command(
            label="Plasmid / Feature Map...",
            command=self.open_plasmid_map,
        )
        seq_m.add_command(
            label="Export Sequence Graphic (SVG/PDF/PNG)...",
            command=self.open_sequence_print_export,
            accelerator=self._accel("seq.plasmid_map"),
        )
        seq_m.add_command(
            label="Contig Assembly (OLC)...",
            command=self.open_contig_assembler,
        )
        seq_m.add_command(
            label="Toggle Linear / Circular Topology",
            command=self.toggle_selected_topology,
        )
        seq_m.add_separator()
        seq_m.add_command(
            label="Sorted Six Frame Translation...",
            command=self.open_sorted_six_frame_translation,
            accelerator=self._accel("seq.six_frame"),
        )
        seq_m.add_separator()
        seq_m.add_command(
            label="Reverse Complement (Selected)",
            command=lambda: self.reverse_complement(False),
        )
        seq_m.add_command(
            label="Reverse Complement (All)", command=lambda: self.reverse_complement(True)
        )
        seq_m.add_separator()
        seq_m.add_command(
            label="DNA -> RNA (T to U)", command=lambda: self.convert_t_u("T", "U")
        )
        seq_m.add_command(
            label="RNA -> DNA (U to T)", command=lambda: self.convert_t_u("U", "T")
        )
        seq_m.add_separator()
        seq_m.add_command(
            label="Translate Alignment (Frame 1)", command=lambda: self.translate_alignment(0)
        )
        seq_m.add_command(
            label="Translate Alignment (Frame 2)", command=lambda: self.translate_alignment(1)
        )
        seq_m.add_command(
            label="Translate Alignment (Frame 3)", command=lambda: self.translate_alignment(2)
        )
        seq_m.add_separator()
        seq_m.add_command(label="Sort by Sequence Name", command=self.sort_by_name)
        seq_m.add_command(label="Sort by Residue at Cursor Column", command=self.sort_by_column)
        menubar.add_cascade(label="Sequence", menu=seq_m)

        align_m = tk.Menu(menubar, tearoff=0)
        align_m.add_command(
            label="Align with MAFFT (Local CLI)",
            command=lambda: self.run_external_aligner("mafft"),
        )
        align_m.add_command(
            label="Align with MUSCLE (Local CLI)",
            command=lambda: self.run_external_aligner("muscle"),
        )
        align_m.add_command(
            label="Align with Clustal Omega (Local CLI)",
            command=lambda: self.run_external_aligner("clustalo"),
        )
        align_m.add_separator()
        align_m.add_command(label="Positional Entropy (Hx) Plot", command=self.show_entropy_plot)
        menubar.add_cascade(label="Alignment", menu=align_m)

        tools_m = tk.Menu(menubar, tearoff=0)
        tools_m.add_command(
            label="Local BLAST+ Search...",
            command=lambda: self.launch_tool_dialog("blastn"),
        )
        tools_m.add_command(
            label="Design PCR Primers (Primer3)...",
            command=lambda: self.launch_tool_dialog("primer3_core"),
        )
        tools_m.add_command(
            label="Auto-Annotate Plasmid (pLannotate)...",
            command=lambda: self.launch_tool_dialog("plannotate"),
        )
        tools_m.add_separator()
        tools_m.add_command(
            label="NCBI Online BLAST...",
            command=lambda: self.launch_tool_dialog("ncbi_blast"),
        )
        tools_m.add_command(
            label="Fetch Region & Tracks from UCSC Genome Browser...",
            command=lambda: self.launch_tool_dialog("ucsc_api"),
        )
        menubar.add_cascade(label="Tools", menu=tools_m)

        self.config(menu=menubar)

    def _build_toolbar(self) -> None:
        prefs = getattr(self.session, "preferences", None)
        ui_sc = getattr(prefs, "ui_scale", 1.0)
        auto_hd = getattr(prefs, "auto_hidpi", True)
        self.toolbar_mgr = CompactToolbarManager(self, ui_scale=ui_sc, auto_hidpi=auto_hd)

        self.toolbar_mgr.add_action("New Alignment", self.new_alignment, tabler_icon="file-plus")
        self.toolbar_mgr.add_action("Open File", self.open_file, tabler_icon="file-open")
        self.toolbar_mgr.add_action("Save File", self.save_file, tabler_icon="device-floppy")
        self.toolbar_mgr.add_separator()
        self.toolbar_mgr.add_action("Copy Selected Sequences", self.copy_selected_sequences, tabler_icon="copy")
        self.toolbar_mgr.add_action("Paste Sequences", self.paste_sequences, tabler_icon="clipboard")
        self.toolbar_mgr.add_action("Undo", self.undo, tabler_icon="arrow-back-up")
        self.toolbar_mgr.add_action("Redo", self.redo, tabler_icon="arrow-forward-up")
        self.toolbar_mgr.add_separator()
        self.toolbar_mgr.add_action("Contig Assembly (OLC)", self.open_contig_assembler, tabler_icon="git-merge")
        self.toolbar_mgr.add_action("Zoom In (+)", lambda: self.zoom(2), tabler_icon="zoom-in")
        self.toolbar_mgr.add_action("Zoom Out (-)", lambda: self.zoom(-2), tabler_icon="zoom-out")
        self.toolbar_mgr.add_separator()
        self.toolbar_mgr.add_radio_group(
            "Mode",
            self.mode_var,
            [("Edit", "edit"), ("Slide", "slide")],
            command=self.redraw,
            min_width_px=92,
        )
        self.toolbar_mgr.add_radio_group(
            "Typing",
            self.edit_mode_var,
            [("Ins", "insert"), ("Ovr", "overwrite")],
            command=self.redraw,
            min_width_px=86,
        )
        self.toolbar_mgr.add_combobox(
            "Sequence Type",
            self.seq_type_var,
            ["DNA", "AA"],
            command=self.redraw,
            width=4,
            min_width_px=54,
        )
        self.toolbar_mgr.add_combobox(
            "Shading Mode",
            self.shade_var,
            ["Color", "Identity", "Dots"],
            command=self.redraw,
            width=8,
            min_width_px=82,
        )

    def _build_workspace(self) -> None:
        container = ttk.Frame(self)
        container.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.canvas = tk.Canvas(
            container, bg="#ffffff", highlightthickness=0, cursor="xterm", takefocus=1
        )
        self.vbar = ttk.Scrollbar(container, orient=tk.VERTICAL, command=self._on_vscroll)
        self.hbar = ttk.Scrollbar(container, orient=tk.HORIZONTAL, command=self._on_hscroll)

        self.canvas.grid(row=0, column=0, sticky="nsew")
        self.vbar.grid(row=0, column=1, sticky="ns")
        self.hbar.grid(row=1, column=0, sticky="ew")

        container.rowconfigure(0, weight=1)
        container.columnconfigure(0, weight=1)

        self.scroll_x = 0
        self.scroll_y = 0

        self.canvas.bind("<Configure>", lambda e: self.redraw())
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
        self.canvas.bind("<Button-4>", lambda e: self._scroll_units(0, -3))
        self.canvas.bind("<Button-5>", lambda e: self._scroll_units(0, 3))

        self.status_var = tk.StringVar(value="Ready")
        status_bar = ttk.Label(
            self, textvariable=self.status_var, relief=tk.SUNKEN, anchor=tk.W, padding=(6, 2)
        )
        status_bar.pack(side=tk.BOTTOM, fill=tk.X)

    def _is_text_input_widget(self, widget: tk.Misc | None) -> bool:
        return isinstance(widget, (ttk.Combobox, tk.Entry, ttk.Entry))

    def _bind_shortcuts(self) -> None:
        for old_seq in getattr(self, "_active_bound_shortcuts", []):
            try:
                self.unbind(old_seq)
            except tk.TclError:
                pass
        self._active_bound_shortcuts = []

        kb = self.session.preferences.keybindings
        action_handlers = {
            "file.new_alignment": (self.new_alignment, False),
            "file.open": (self.open_file, False),
            "file.save": (self.save_file, False),
            "file.close_window": (self.close_window, False),
            "edit.undo": (self.undo, True),
            "edit.redo": (self.redo, True),
            "edit.cut_fragment": (self.cut_fragment, True),
            "edit.copy_fragment": (self.copy_fragment, True),
            "edit.paste_fragment": (self.paste_fragment, True),
            "edit.cut_sequences": (self.cut_selected_sequences, True),
            "edit.copy_sequences": (self.copy_selected_sequences, True),
            "edit.paste_sequences": (self.paste_sequences, True),
            "edit.delete_sequences": (self.delete_selected_seq, True),
            "edit.select_all": (self.select_all_sequences, True),
            "edit.toggle_lock": (self.toggle_lock_row, True),
            "edit.toggle_edit_mode": (self.toggle_edit_mode, True),
            "edit.preferences": (self.open_preferences, False),
            "seq.new_sequence": (self.new_sequence, True),
            "seq.edit_sequence": (self.open_sequence_editor, True),
            "seq.six_frame": (self.open_sorted_six_frame_translation, True),
            "seq.plasmid_map": (self.open_plasmid_map, True),
        }

        def _bind_seq(seq_str: str, fn, guard_text: bool) -> None:
            if not seq_str:
                return
            try:
                if guard_text:
                    self.bind(
                        seq_str,
                        lambda e, cb=fn: None if self._is_text_input_widget(e.widget) else cb(),
                    )
                else:
                    self.bind(seq_str, lambda e, cb=fn: cb())
                self._active_bound_shortcuts.append(seq_str)
            except tk.TclError:
                pass

        for act_id, (handler, guard) in action_handlers.items():
            seq_str = kb.get(act_id, DEFAULT_KEYBINDINGS.get(act_id, ""))
            _bind_seq(seq_str, handler, guard)
            if "-Shift-" in seq_str and len(seq_str) > 3 and seq_str[-2].isalpha():
                alt_ch = seq_str[-2].lower() if seq_str[-2].isupper() else seq_str[-2].upper()
                alt_seq = seq_str[:-2] + alt_ch + ">"
                _bind_seq(alt_seq, handler, guard)

        _bind_seq(
            "<Control-KP_Delete>",
            self.delete_selected_seq,
            True,
        )

        self.bind(
            "<Left>",
            lambda e: None if self._is_text_input_widget(e.widget) else self._move_cursor(0, -1),
        )
        self.bind(
            "<Right>",
            lambda e: None if self._is_text_input_widget(e.widget) else self._move_cursor(0, 1),
        )
        self.bind(
            "<Shift-Left>",
            lambda e: None
            if self._is_text_input_widget(e.widget)
            else self._extend_block_selection(0, -1),
        )
        self.bind(
            "<Shift-Right>",
            lambda e: None
            if self._is_text_input_widget(e.widget)
            else self._extend_block_selection(0, 1),
        )
        self.bind(
            "<Shift-Up>",
            lambda e: None
            if self._is_text_input_widget(e.widget)
            else self._extend_block_selection(-1, 0),
        )
        self.bind(
            "<Shift-Down>",
            lambda e: None
            if self._is_text_input_widget(e.widget)
            else self._extend_block_selection(1, 0),
        )
        self.bind(
            "<Up>",
            lambda e: None if self._is_text_input_widget(e.widget) else self._move_cursor(-1, 0),
        )
        self.bind(
            "<Down>",
            lambda e: None if self._is_text_input_widget(e.widget) else self._move_cursor(1, 0),
        )
        self.bind("<space>", self._on_space_key)
        self.bind(
            "<BackSpace>",
            lambda e: None if self._is_text_input_widget(e.widget) else self.delete_at_cursor(),
        )
        self.bind(
            "<Delete>",
            lambda e: None if self._is_text_input_widget(e.widget) else self.delete_forward(),
        )
        self.bind("<Key>", self._on_char_key)

    def toggle_edit_mode(self) -> str:
        new_mode = "overwrite" if self.edit_mode_var.get() == "insert" else "insert"
        self.edit_mode_var.set(new_mode)
        self.redraw()
        return "break"

    def _load_demo_alignment(self) -> None:
        demo = "\n".join([
            ">Homo_sapiens_HBB",
            "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAG",
            ">Pan_troglodytes_HBB",
            "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAG",
            ">Mus_musculus_Hbb-b1",
            "ATGGTGCACCTGACTGATGCTGAGAAGGCTGCTGTCTCTTGCCTGTGGGGAAAGGTGAACTCCGATGAAGTTGGTGGTGAG",
            ">Rattus_norvegicus_Hbb",
            "ATGGTGCACCTAACTGATGCTGAGAAGGCTACTGTTAGTGGCCTGTGGGGAAAGGTGAACCCTGATAATGTTGGCGCTGAG",
            ">Gallus_gallus_HBBA",
            "ATGGTGCACTGGACTGCTGAGGAGAAGCAGCTCATCACCGGCCTCTGGGGCAAGGTCAATGTGGCCGAATGTGGGGCCGAA",
        ])
        self.records = parse_sequences(demo)
        self.selected_rows = {0} if self.records else set()
        self._explicitly_deselected = False
        self.redraw()

    def _effective_selected_rows(self) -> list[int]:
        if not self.records:
            return []
        valid = sorted(r for r in self.selected_rows if 0 <= r < len(self.records))
        if valid:
            return valid
        if self._explicitly_deselected:
            return []
        if 0 <= self.cursor_row < len(self.records):
            return [self.cursor_row]
        return []

    def select_all_sequences(self) -> str:
        if self.records:
            self.selected_rows = set(range(len(self.records)))
            self._explicitly_deselected = False
            self.redraw()
        return "break"

    def _normalized_block_selection(self) -> tuple[int, int, int, int] | None:
        if self.block_selection is None or not self.records:
            return None
        r0, r1, c0, c1 = self.block_selection
        lo_r = max(0, min(r0, r1, len(self.records) - 1))
        hi_r = max(0, min(max(r0, r1), len(self.records) - 1))
        lo_c = max(0, min(c0, c1))
        hi_c = max(0, max(c0, c1))
        return (lo_r, hi_r, lo_c, hi_c)

    def _extend_block_selection(self, d_row: int, d_col: int) -> str:
        if not self.records or not (0 <= self.cursor_row < len(self.records)):
            return "break"
        max_r = len(self.records) - 1
        max_c = max(0, self.max_cols - 1)

        if self._block_drag_anchor is None or self.block_selection is None:
            anchor_r = max(0, min(max_r, self.cursor_row))
            anchor_c = max(0, min(max_c, self.cursor_col))
            self._block_drag_anchor = (anchor_r, anchor_c)
        else:
            anchor_r, anchor_c = self._block_drag_anchor

        new_r = max(0, min(max_r, self.cursor_row + d_row))
        new_c = max(0, min(max_c, self.cursor_col + d_col))
        self.cursor_row = new_r
        self.cursor_col = new_c
        self.block_selection = (
            min(anchor_r, new_r),
            max(anchor_r, new_r),
            min(anchor_c, new_c),
            max(anchor_c, new_c),
        )
        self.redraw()
        return "break"

    def cut_fragment(self) -> str:
        """Cut selected block/fragment (or residue at cursor) to OS clipboard and remove from sequence(s)."""
        if not self.records or not (0 <= self.cursor_row < len(self.records)):
            return "break"

        blk = self._normalized_block_selection()
        if blk is not None:
            r0, r1, c0, c1 = blk
            unlocked_rows = [r for r in range(r0, r1 + 1) if not self.records[r].locked]
            if not unlocked_rows:
                self.status_var.set("All sequences in selection are locked (Ctrl+L to unlock).")
                return "break"
            lines: list[str] = []
            for r in range(r0, r1 + 1):
                rec = self.records[r]
                lines.append("".join(rec.seq[c0 : min(len(rec), c1 + 1)]))
            clip_payload = "\n".join(lines)
            self.clipboard_clear()
            self.clipboard_append(clip_payload)
            self.update()

            self._push_undo()
            for r in unlocked_rows:
                rec = self.records[r]
                if c0 < len(rec):
                    del rec.seq[c0 : min(len(rec), c1 + 1)]
            self.cursor_row = r0
            self.cursor_col = c0
            self.block_selection = None
            self._block_drag_anchor = None
            self.redraw()
            self.status_var.set(
                f"Cut block rows {r0 + 1}–{r1 + 1}, cols {c0 + 1}–{c1 + 1} to clipboard."
            )
            return "break"

        rec = self.records[self.cursor_row]
        if rec.locked:
            self.status_var.set(f"Sequence '{rec.name}' is locked (Ctrl+L to unlock).")
            return "break"
        if self.cursor_col >= len(rec):
            self.status_var.set("No residue at cursor to cut.")
            return "break"

        frag = rec.seq[self.cursor_col]
        self.clipboard_clear()
        self.clipboard_append(frag)
        self.update()

        self._push_undo()
        col_1 = self.cursor_col + 1
        del rec.seq[self.cursor_col]
        self.redraw()
        self.status_var.set(f"Cut 1 residue from {rec.name} (col {col_1}) to clipboard.")
        return "break"

    def copy_fragment(self) -> str:
        """Copy selected block/fragment (or residue at cursor) as sequence text to OS clipboard."""
        if not self.records or not (0 <= self.cursor_row < len(self.records)):
            return "break"

        blk = self._normalized_block_selection()
        if blk is not None:
            r0, r1, c0, c1 = blk
            lines = [
                "".join(self.records[r].seq[c0 : min(len(self.records[r]), c1 + 1)])
                for r in range(r0, r1 + 1)
            ]
            clip_payload = "\n".join(lines)
            self.clipboard_clear()
            self.clipboard_append(clip_payload)
            self.update()
            self.status_var.set(
                f"Copied selection (rows {r0 + 1}–{r1 + 1}, cols {c0 + 1}–{c1 + 1}) to clipboard."
            )
            return "break"

        rec = self.records[self.cursor_row]
        if self.cursor_col >= len(rec):
            self.status_var.set("No residue at cursor to copy.")
            return "break"
        frag = rec.seq[self.cursor_col]
        span_desc = f"col {self.cursor_col + 1}"

        self.clipboard_clear()
        self.clipboard_append(frag)
        self.update()
        self.status_var.set(
            f"Copied {len(frag)} residue(s) from {rec.name} ({span_desc}) to clipboard."
        )
        return "break"

    def paste_fragment(self) -> str:
        """Paste clipboard sequence text at the cursor (or replace selected block) in target row(s)."""
        if not self.records or not (0 <= self.cursor_row < len(self.records)):
            self.status_var.set("No target sequence selected for fragment paste.")
            return "break"

        try:
            clip_text = self.clipboard_get()
        except tk.TclError:
            self.status_var.set("Clipboard is empty or contains non-text data.")
            return "break"

        if not clip_text or not clip_text.strip():
            self.status_var.set("Clipboard is empty.")
            return "break"

        seq_lines = [
            ln.strip()
            for ln in clip_text.splitlines()
            if ln.strip() and not ln.strip().startswith(">")
        ]
        if not seq_lines:
            self.status_var.set("Clipboard does not contain valid sequence characters.")
            return "break"

        blk = self._normalized_block_selection()
        if blk is not None:
            r0, r1, c0, c1 = blk
            unlocked = [r for r in range(r0, r1 + 1) if not self.records[r].locked]
            if not unlocked:
                self.status_var.set("All sequences in selection are locked (Ctrl+L to unlock).")
                return "break"
            self._push_undo()
            for offset, r in enumerate(range(r0, r1 + 1)):
                rec = self.records[r]
                if rec.locked:
                    continue
                line_src = seq_lines[offset] if offset < len(seq_lines) else seq_lines[-1]
                chars = [ch for ch in line_src.upper() if re.match(r"^[A-Z\*\-\.]$", ch)]
                while len(rec.seq) < c0:
                    rec.seq.append("-")
                rec.seq[c0 : c1 + 1] = chars
            self.cursor_row = r0
            self.cursor_col = c0
            self.block_selection = None
            self._block_drag_anchor = None
            self.redraw()
            self.status_var.set(f"Replaced selection at cols {c0 + 1}–{c1 + 1}.")
            return "break"

        rec = self.records[self.cursor_row]
        if rec.locked:
            self.status_var.set(f"Sequence '{rec.name}' is locked (Ctrl+L to unlock).")
            return "break"

        raw_seq = "".join(seq_lines).upper()
        chars = [ch for ch in raw_seq if re.match(r"^[A-Z\*\-\.]$", ch)]
        if not chars:
            self.status_var.set("Clipboard does not contain valid sequence characters.")
            return "break"

        self._push_undo()
        if self.edit_mode_var.get() == "overwrite":
            while len(rec.seq) < self.cursor_col:
                rec.seq.append("-")
            end_pos = self.cursor_col + len(chars)
            rec.seq[self.cursor_col : end_pos] = chars
            action_desc = f"Overwrote {len(chars)} residue(s) starting at col {self.cursor_col + 1}"
            self.cursor_col = end_pos
        else:
            while len(rec.seq) < self.cursor_col:
                rec.seq.append("-")
            rec.seq[self.cursor_col : self.cursor_col] = chars
            action_desc = f"Inserted {len(chars)} residue(s) at col {self.cursor_col + 1}"
            self.cursor_col += len(chars)

        self.redraw()
        self.status_var.set(f"{action_desc} in {rec.name}.")
        return "break"

    def cut_selected_sequences(self) -> str:
        """Cut entire selected SequenceRecord(s) to clipboard and remove them from the alignment."""
        rows = self._effective_selected_rows()
        if not rows:
            return "break"
        chosen = [self.records[r] for r in rows]
        self.session.copy_records_to_clipboard(chosen, self)

        self._push_undo()
        ref_rec = (
            self.records[self.reference_row]
            if (self.reference_row is not None and 0 <= self.reference_row < len(self.records))
            else None
        )
        for r in reversed(rows):
            del self.records[r]
        if ref_rec is not None and ref_rec in self.records:
            self.reference_row = self.records.index(ref_rec)
        else:
            self.reference_row = None
        self.cursor_row = max(0, min(self.cursor_row, len(self.records) - 1))
        self.selected_rows = {self.cursor_row} if self.records else set()
        self._explicitly_deselected = False
        self.block_selection = None
        self._block_drag_anchor = None
        self._update_window_title()
        self.redraw()
        self.status_var.set(f"Cut {len(chosen)} full sequence(s) to clipboard.")
        return "break"

    def copy_selected_sequences(self) -> str:
        """Copy entire selected SequenceRecord(s) (including annotations) to clipboard."""
        rows = self._effective_selected_rows()
        if not rows:
            return "break"
        chosen = [self.records[r] for r in rows]
        self.session.copy_records_to_clipboard(chosen, self)
        self.status_var.set(f"Copied {len(chosen)} full sequence(s) to clipboard.")
        return "break"

    def _unique_name_for_window(self, base_name: str, existing_names: set[str]) -> str:
        if base_name not in existing_names:
            return base_name
        candidate = f"{base_name}_copy"
        counter = 2
        while candidate in existing_names:
            candidate = f"{base_name}_copy{counter}"
            counter += 1
        return candidate

    def append_records(self, incoming: list[SequenceRecord]) -> None:
        """Append incoming SequenceRecords (preserving annotations) with undo support."""
        if not incoming:
            return
        self._push_undo()
        existing_names = {r.name for r in self.records}
        start_row = len(self.records)
        for rec in incoming:
            unique_name = self._unique_name_for_window(rec.name, existing_names)
            existing_names.add(unique_name)
            self.records.append(rec.clone(new_name=unique_name))
        self.selected_rows = set(range(start_row, len(self.records)))
        self._explicitly_deselected = False
        self.cursor_row = start_row
        self.selection_anchor = start_row
        self.block_selection = None
        self._update_window_title()
        self.redraw()
        self.status_var.set(f"Added {len(incoming)} sequence(s) to alignment.")

    def paste_sequences(self) -> str:
        """Paste entire SequenceRecord(s) from clipboard as new rows in the alignment."""
        incoming = self.session.get_records_from_clipboard(self)
        if not incoming:
            self.status_var.set("Clipboard does not contain sequence data.")
            return "break"

        self._push_undo()
        existing_names = {r.name for r in self.records}
        prepared: list[SequenceRecord] = []
        for rec in incoming:
            unique_name = self._unique_name_for_window(rec.name, existing_names)
            existing_names.add(unique_name)
            prepared.append(rec.clone(new_name=unique_name))

        insert_at = (
            min(len(self.records), self.cursor_row + 1) if self.records else 0
        )
        if self.reference_row is not None and insert_at <= self.reference_row:
            self.reference_row += len(prepared)
        self.records[insert_at:insert_at] = prepared
        self.selected_rows = set(range(insert_at, insert_at + len(prepared)))
        self._explicitly_deselected = False
        self.cursor_row = insert_at
        self.selection_anchor = insert_at
        self.block_selection = None
        self._update_window_title()
        self.redraw()
        self.status_var.set(f"Pasted {len(prepared)} sequence(s) at row {insert_at + 1}.")
        return "break"

    def open_chromatogram_dialog(self) -> None:
        path = filedialog.askopenfilename(
            title="Open Sanger Trace (.ab1 / .abi / .scf)",
            filetypes=[("Sanger Chromatograms", "*.ab1 *.abi *.scf"), ("All Files", "*.*")],
            parent=self,
        )
        if not path:
            return
        try:
            chrom = load_chromatogram_file(path)
            ChromatogramWindow(self, chrom)
        except Exception as exc:
            messagebox.showerror("Chromatogram Error", str(exc), parent=self)

    def _push_undo(self) -> None:
        snapshot = [r.clone() for r in self.records]
        self.undo_stack.append(snapshot)
        if len(self.undo_stack) > 40:
            self.undo_stack.pop(0)
        self.redo_stack.clear()

    def _apply_history_snapshot(self, snapshot: list[SequenceRecord]) -> None:
        self._cancel_inline_rename(redraw=False)
        self.records = [r.clone() for r in snapshot]
        self.controller.records = self.records
        self.selected_rows = {
            r for r in self.selected_rows if 0 <= r < len(self.records)
        }
        self._explicitly_deselected = False
        if self.reference_row is not None and not (0 <= self.reference_row < len(self.records)):
            self.reference_row = None
        self.cursor_row = max(0, min(self.cursor_row, len(self.records) - 1))
        self.block_selection = None
        self._block_drag_anchor = None
        self._update_window_title()
        self.redraw()

    def undo(self) -> None:
        if not self.undo_stack:
            return
        current_snapshot = [r.clone() for r in self.records]
        self.redo_stack.append(current_snapshot)
        if len(self.redo_stack) > 40:
            self.redo_stack.pop(0)
        snapshot = self.undo_stack.pop()
        self._apply_history_snapshot(snapshot)

    def redo(self) -> None:
        if not self.redo_stack:
            return
        current_snapshot = [r.clone() for r in self.records]
        self.undo_stack.append(current_snapshot)
        if len(self.undo_stack) > 40:
            self.undo_stack.pop(0)
        snapshot = self.redo_stack.pop()
        self._apply_history_snapshot(snapshot)

    @property
    def max_cols(self) -> int:
        return max((len(r) for r in self.records), default=0)

    def chunk_cols_per_block(self) -> int:
        """Return nucleotide chunk width (in multiples of 10) fitting the current canvas grid."""
        cw = self.canvas.winfo_width() if hasattr(self, "canvas") else 0
        grid_w = max(10 * self.cell_w, (cw - self.name_col_w) if cw > 0 else 50 * self.cell_w)
        usable_cols = max(10, grid_w // max(1, self.cell_w))
        return max(10, (usable_cols // 10) * 10)

    def redraw(self) -> None:
        if self._rename_entry is not None:
            self._reposition_inline_rename()
            return

        self.canvas.delete("all")
        cw = self.canvas.winfo_width()
        ch = self.canvas.winfo_height()
        if cw <= 10 or ch <= 10:
            return

        total_rows = len(self.records)
        total_cols = self.max_cols

        grid_w = max(1, cw - self.name_col_w)
        grid_h = max(1, ch - self.header_h)
        vis_cols = max(1, grid_w // self.cell_w + 2)
        vis_rows = max(1, grid_h // self.cell_h + 2)

        self.scroll_x = max(0, min(self.scroll_x, max(0, total_cols - vis_cols + 2)))
        self.scroll_y = max(0, min(self.scroll_y, max(0, total_rows - vis_rows + 2)))

        if total_cols > 0:
            self.hbar.set(
                self.scroll_x / max(1, total_cols),
                min(1.0, (self.scroll_x + vis_cols) / max(1, total_cols)),
            )
        else:
            self.hbar.set(0, 1)

        if total_rows > 0:
            self.vbar.set(
                self.scroll_y / max(1, total_rows),
                min(1.0, (self.scroll_y + vis_rows) / max(1, total_rows)),
            )
        else:
            self.vbar.set(0, 1)

        prefs = self.session.preferences
        ui_theme = prefs.resolved_ui_theme()
        nuc_palette = prefs.resolved_nuc_colors()
        aa_palette = prefs.resolved_aa_colors()
        self.canvas.configure(bg=ui_theme["canvas_bg"])

        consensus, freqs = compute_consensus(self.records)
        base_palette = nuc_palette if self.seq_type_var.get() == "DNA" else aa_palette
        shade_mode = self._normalized_shade_mode()
        thresh = self.threshold_var.get()
        base_pt = int(getattr(prefs, "font_size", 10))
        zoom_offset = int(getattr(self, "_font_zoom_offset", 0))
        font_sz = max(7, min(28, base_pt + zoom_offset))
        eff_h = max(float(self.cell_h), font_sz + 9.0)
        self._eff_cell_h = eff_h
        eff_cell_w = self._effective_cell_w(font_sz=font_sz)
        self._eff_cell_w = eff_cell_w
        seq_font = (prefs.font_family, font_sz, "bold")
        ui_pt = max(8, min(18, round(base_pt * 0.9)))
        ui_font = ("TkDefaultFont", ui_pt)

        ref_idx = (
            self.reference_row
            if (self.reference_row is not None and 0 <= self.reference_row < total_rows)
            else None
        )
        ref_rec = self.records[ref_idx] if ref_idx is not None else None

        end_row = min(total_rows, self.scroll_y + vis_rows)
        end_col = min(total_cols, self.scroll_x + vis_cols)

        blk_sel = self._normalized_block_selection()

        for r_idx in range(self.scroll_y, end_row):
            rec = self.records[r_idx]
            row_palette = aa_palette if rec.is_toggled_protein else base_palette
            y0 = self.header_h + (r_idx - self.scroll_y) * self.cell_h
            y1 = y0 + self.cell_h

            chunk_step = self.chunk_cols_per_block()
            for c_idx in range(self.scroll_x, end_col):
                x0 = self.name_col_w + (c_idx - self.scroll_x) * eff_cell_w
                if c_idx > 0 and c_idx % 10 == 0 and c_idx % chunk_step != 0:
                    self.canvas.create_line(x0, 0, x0, self.header_h, fill="#90a4ae", width=1)
                elif c_idx > 0 and c_idx % chunk_step == 0:
                    self.canvas.create_line(x0, 0, x0, ch, fill="#546e7a", width=1.5, dash=(3, 2))
                x1 = x0 + eff_cell_w
                ch_val = rec.seq[c_idx] if c_idx < len(rec) else " "
                disp_ch = ch_val

                if shade_mode == "identity":
                    if ch_val in ("-", ".", " "):
                        bg, fg = "#ffffff", "#9e9e9e"
                    elif (
                        c_idx < len(consensus)
                        and ch_val == consensus[c_idx]
                        and freqs[c_idx] >= thresh
                    ):
                        bg, fg = "#212121", "#ffffff"
                    elif c_idx < len(consensus) and ch_val == consensus[c_idx]:
                        bg, fg = "#9e9e9e", "#000000"
                    else:
                        bg, fg = "#ffffff", "#212121"
                elif shade_mode == "dots":
                    if ref_rec is not None:
                        ref_ch = ref_rec.seq[c_idx] if c_idx < len(ref_rec) else None
                        is_match = (
                            r_idx != ref_idx
                            and ch_val not in ("-", ".", " ")
                            and ref_ch not in (None, "-", ".", " ")
                            and ch_val == ref_ch
                        )
                    else:
                        cons_ch = consensus[c_idx] if c_idx < len(consensus) else None
                        is_match = (
                            ch_val not in ("-", ".", " ")
                            and cons_ch not in (None, "-", ".", " ")
                            and ch_val == cons_ch
                        )
                    if is_match:
                        disp_ch = "."
                        bg, fg = "#ffffff", "#757575"
                    else:
                        bg, fg = row_palette.get(ch_val, ("#ffffff", "#212121"))
                else:
                    bg, fg = row_palette.get(ch_val, ("#ffffff", "#212121"))

                in_blk = (
                    blk_sel is not None
                    and blk_sel[0] <= r_idx <= blk_sel[1]
                    and blk_sel[2] <= c_idx <= blk_sel[3]
                )
                if in_blk:
                    bg = "#fff59d"

                self.canvas.create_rectangle(x0, y0, x1, y1, fill=bg, outline="#e0e0e0")
                if disp_ch != " ":
                    self.canvas.create_text(
                        (x0 + x1) / 2, (y0 + y1) / 2, text=disp_ch, fill=fg, font=seq_font
                    )

        # Draw block / column selection bounding box if present
        if blk_sel is not None:
            b_r0, b_r1, b_c0, b_c1 = blk_sel
            vis_r0 = max(self.scroll_y, b_r0)
            vis_r1 = min(end_row - 1, b_r1)
            vis_c0 = max(self.scroll_x, b_c0)
            vis_c1 = min(end_col - 1, b_c1)
            if vis_r0 <= vis_r1 and vis_c0 <= vis_c1:
                fx0 = self.name_col_w + (vis_c0 - self.scroll_x) * eff_cell_w
                fx1 = self.name_col_w + (vis_c1 + 1 - self.scroll_x) * eff_cell_w
                fy0 = self.header_h + (vis_r0 - self.scroll_y) * self.cell_h
                fy1 = self.header_h + (vis_r1 + 1 - self.scroll_y) * self.cell_h
                self.canvas.create_rectangle(
                    fx0, fy0, fx1, fy1, outline="#f57f17", width=2
                )

        # Cursor rendering
        if 0 <= self.cursor_row < total_rows and self.scroll_y <= self.cursor_row < end_row:
            is_overwrite = self.edit_mode_var.get() == "overwrite"
            max_vis_cursor_col = end_col - 1 if is_overwrite else end_col
            if self.scroll_x <= self.cursor_col <= max_vis_cursor_col:
                cx0 = self.name_col_w + (self.cursor_col - self.scroll_x) * self.cell_w
                cy0 = self.header_h + (self.cursor_row - self.scroll_y) * self.cell_h
                cy1 = cy0 + self.cell_h
                if is_overwrite:
                    self.canvas.create_rectangle(
                        cx0, cy0, cx0 + self.cell_w, cy1, outline="#ff6d00", width=2
                    )
                else:
                    caret_x = max(self.name_col_w + 1, cx0)
                    caret_color = "#00838f"
                    self.canvas.create_line(
                        caret_x, cy0 + 1, caret_x, cy1 - 1, fill=caret_color, width=2
                    )
                    self.canvas.create_line(
                        caret_x - 3, cy0 + 1, caret_x + 3, cy0 + 1, fill=caret_color, width=2
                    )
                    self.canvas.create_line(
                        caret_x - 3, cy1 - 1, caret_x + 3, cy1 - 1, fill=caret_color, width=2
                    )

        # Column header & consensus ruler
        self.canvas.create_rectangle(
            self.name_col_w, 0, cw, self.header_h, fill=ui_theme["header_bg"], outline=ui_theme["splitter_fg"]
        )
        for c_idx in range(self.scroll_x, end_col):
            x0 = self.name_col_w + (c_idx - self.scroll_x) * eff_cell_w
            x1 = x0 + eff_cell_w
            if blk_sel is not None and blk_sel[2] <= c_idx <= blk_sel[3]:
                self.canvas.create_rectangle(
                    x0, 1, x1, self.header_h - 1, fill="#ffe082", outline=""
                )
            pos_1 = c_idx + 1
            if pos_1 == 1 or pos_1 % 10 == 0:
                self.canvas.create_line(
                    x0 + self.cell_w / 2, 14, x0 + self.cell_w / 2, 22, fill=ui_theme["ruler_fg"]
                )
                self.canvas.create_text(
                    x0 + self.cell_w / 2,
                    8,
                    text=str(pos_1),
                    font=("TkDefaultFont", 8),
                    fill=ui_theme["ruler_fg"],
                )
            if c_idx < len(consensus):
                self.canvas.create_text(
                    (x0 + x1) / 2, 34, text=consensus[c_idx], font=seq_font, fill=ui_theme["header_fg"]
                )

        # Sequence names pane
        self.canvas.create_rectangle(
            0, self.header_h, self.name_col_w, ch, fill=ui_theme["name_bg"], outline=ui_theme["corner_bg"]
        )
        for r_idx in range(self.scroll_y, end_row):
            rec = self.records[r_idx]
            y0 = self.header_h + (r_idx - self.scroll_y) * self.cell_h
            y1 = y0 + self.cell_h
            is_selected = r_idx in self.selected_rows
            is_ref = r_idx == ref_idx
            is_drag_src = self._name_drag_active and r_idx == self._name_drag_start_row
            if is_drag_src:
                row_bg = "#ffe082"
            elif is_ref:
                row_bg = "#c8e6c9" if is_selected else ui_theme["name_ref_bg"]
            elif is_selected and r_idx == self.cursor_row:
                row_bg = ui_theme["name_active_bg"]
            elif is_selected:
                row_bg = ui_theme["name_selected_bg"]
            else:
                row_bg = ui_theme["name_bg"]
            self.canvas.create_rectangle(
                0, y0, self.name_col_w, y1, fill=row_bg, outline=ui_theme["grid_outline"]
            )
            prefix = "[L] " if rec.locked else ""
            ref_tag = "[REF] " if is_ref else ""
            circ_tag = " [O]" if rec.is_circular else ""
            aa_tag = " [AA]" if rec.is_toggled_protein else ""
            ann_tag = f" [{len(rec.annotations)}]" if rec.annotations else ""
            max_label_px = max(12.0, float(self.name_col_w) - 14.0)
            full_label = f"{ref_tag}{prefix}{rec.name}{circ_tag}{aa_tag}{ann_tag}"
            label = self._truncate_text_to_px(full_label, ui_font, max_label_px)
            text_color = (
                "#b71c1c"
                if rec.locked
                else ("#1b5e20" if is_ref else "#212121")
            )
            self.canvas.create_text(
                8,
                (y0 + y1) / 2,
                anchor=tk.W,
                text=label,
                font=ui_font,
                fill=text_color,
            )

        # Drop indicator bar while dragging a sequence name to reorder
        if (
            self._name_drag_active
            and self._name_drag_start_row is not None
            and self._name_drag_target_row is not None
            and self._name_drag_start_row != self._name_drag_target_row
        ):
            src_r = self._name_drag_start_row
            dst_r = self._name_drag_target_row
            line_row = dst_r if dst_r < src_r else dst_r + 1
            if self.scroll_y <= line_row <= end_row:
                drop_y = self.header_h + (line_row - self.scroll_y) * self.cell_h
                self.canvas.create_line(
                    2, drop_y, cw - 2, drop_y, fill="#1565c0", width=3
                )

        self.canvas.create_rectangle(
            0, 0, self.name_col_w, self.header_h, fill="#cfd8dc", outline="#90a4ae"
        )
        hdr_max_px = max(12.0, float(self.name_col_w) - 14.0)
        hdr_bold_font = ("TkDefaultFont", 9, "bold")
        hdr_ital_font = ("TkDefaultFont", 9, "italic")
        seq_cnt_txt = self._truncate_text_to_px(f"Sequences: {total_rows}", hdr_bold_font, hdr_max_px)
        self.canvas.create_text(
            8, 12, anchor=tk.W, text=seq_cnt_txt, font=hdr_bold_font
        )
        raw_cons_label = (
            f"Ref: {ref_rec.name}"
            if (shade_mode == "dots" and ref_rec is not None)
            else "Consensus"
        )
        cons_label = self._truncate_text_to_px(raw_cons_label, hdr_ital_font, hdr_max_px)
        self.canvas.create_text(
            8, 34, anchor=tk.W, text=cons_label, font=hdr_ital_font, fill="#1a237e"
        )

        # Movable vertical divider between sequence names pane and sequence grid pane
        splitter_color = (
            "#1565c0"
            if (self._resizing_name_pane or self._hovering_splitter)
            else "#90a4ae"
        )
        splitter_w = 3 if (self._resizing_name_pane or self._hovering_splitter) else 2
        self.canvas.create_line(
            self.name_col_w, 0, self.name_col_w, ch, fill=splitter_color, width=splitter_w
        )

        # Floating hover tooltip
        if self._hover_tooltip is not None and not self._resizing_name_pane and not self._name_drag_active:
            hx, hy, tip_text = self._hover_tooltip
            tip_font = ("TkDefaultFont", 8)
            pad_x, pad_y = 6, 3
            est_w = len(tip_text) * 6 + pad_x * 2
            est_h = 20
            tx0 = min(max(4, hx + 12), max(4, cw - est_w - 4))
            ty0 = hy + 16
            if ty0 + est_h > ch - 4:
                ty0 = max(4, hy - est_h - 6)
            self.canvas.create_rectangle(
                tx0,
                ty0,
                tx0 + est_w,
                ty0 + est_h,
                fill="#fffde7",
                outline="#616161",
                width=1,
            )
            self.canvas.create_text(
                tx0 + pad_x,
                ty0 + est_h / 2,
                anchor=tk.W,
                text=tip_text,
                font=tip_font,
                fill="#212121",
            )

        self._update_status_bar()

    def _update_status_bar(self) -> None:
        if self._hover_tooltip is not None:
            self.status_var.set(self._hover_tooltip[2])
            return

        total_rows = len(self.records)
        if total_rows > 0 and 0 <= self.cursor_row < total_rows:
            cur_rec = self.records[self.cursor_row]
            ungapped = sum(
                1 for x in cur_rec.seq[: self.cursor_col + 1] if x not in ("-", ".")
            )
            sel_cnt = len(self._effective_selected_rows())
            blk_info = ""
            blk_sel = self._normalized_block_selection()
            if blk_sel is not None:
                r0, r1, c0, c1 = blk_sel
                n_r = r1 - r0 + 1
                n_c = c1 - c0 + 1
                blk_info = f" | Selected block: rows {r0 + 1}–{r1 + 1} ({n_r}), cols {c0 + 1}–{c1 + 1} ({n_c})"
            mode_label = (
                f"{self.mode_var.get().upper()} ({self.edit_mode_var.get().upper()})"
                if self.mode_var.get() == "edit"
                else "SLIDE"
            )
            ref_info = ""
            if (
                self.reference_row is not None
                and 0 <= self.reference_row < total_rows
                and self._normalized_shade_mode() == "dots"
            ):
                ref_info = f" | Ref: {self.records[self.reference_row].name}"
            self.status_var.set(
                f"Seq: {cur_rec.name} ({self.cursor_row + 1}/{total_rows}, {sel_cnt} seqs) | "
                f"Col: {self.cursor_col + 1} (Ungapped: {ungapped}) | "
                f"Len: {len(cur_rec)} | Mode: {mode_label}{ref_info}{blk_info}"
            )
        else:
            self.status_var.set(
                "Empty alignment — Paste sequences (Ctrl+Shift+V) or Open a file (Ctrl+O)"
            )

    def _on_vscroll(self, *args) -> None:
        self._commit_inline_rename(redraw=False)
        if args[0] == "moveto":
            self.scroll_y = int(float(args[1]) * len(self.records))
        elif args[0] == "scroll":
            self.scroll_y += int(args[1])
        self.redraw()

    def _on_hscroll(self, *args) -> None:
        if args[0] == "moveto":
            self.scroll_x = int(float(args[1]) * self.max_cols)
        elif args[0] == "scroll":
            self.scroll_x += int(args[1])
        self.redraw()

    def _scroll_units(self, dx: int, dy: int) -> None:
        if dy != 0:
            self._commit_inline_rename(redraw=False)
        self.scroll_x = max(0, self.scroll_x + dx)
        self.scroll_y = max(0, self.scroll_y + dy)
        self.redraw()

    def _on_mouse_wheel(self, event) -> None:
        delta = -1 if event.delta > 0 else 1
        if event.state & 0x1:
            self._scroll_units(delta * 5, 0)
        else:
            self._scroll_units(0, delta * 3)

    def zoom(self, delta: int) -> None:
        self._font_zoom_offset = max(-5, min(10, int(getattr(self, "_font_zoom_offset", 0)) + int(delta)))
        self.cell_w = max(8, min(36, self.cell_w + delta))
        self.cell_h = max(14, min(42, self.cell_h + delta))
        self.redraw()

    def _truncate_text_to_px(self, text: str, font_spec: tuple, max_px: float) -> str:
        """Truncate `text` with an ellipsis so its rendered pixel width fits within `max_px`."""
        if not text:
            return ""
        limit = max(8.0, float(max_px))
        try:
            fobj = tkfont.Font(root=self.canvas, font=font_spec)
            if fobj.measure(text) <= limit:
                return text
            ellipsis = "…"
            ell_w = fobj.measure(ellipsis)
            if ell_w >= limit:
                return ellipsis
            lo, hi = 0, len(text)
            while lo < hi:
                mid = (lo + hi + 1) // 2
                if fobj.measure(text[:mid]) + ell_w <= limit:
                    lo = mid
                else:
                    hi = mid - 1
            return (text[:lo] + ellipsis) if lo > 0 else ellipsis
        except Exception:
            max_chars = max(1, int(limit // 8.0))
            return text if len(text) <= max_chars else (text[: max(1, max_chars - 1)] + "…")

    def _effective_cell_w(self, font_sz: int | None = None) -> float:
        prefs = getattr(self.session, "preferences", None)
        base_pt = int(getattr(prefs, "font_size", 10))
        zoom_offset = int(getattr(self, "_font_zoom_offset", 0))
        sz = font_sz if font_sz is not None else max(7, min(28, base_pt + zoom_offset))
        font_fam = getattr(prefs, "font_family", "Courier New")
        seq_font = (font_fam, sz, "bold")
        try:
            measured_glyph_w = float(tkfont.Font(root=self.canvas, font=seq_font).measure("W"))
        except Exception:
            measured_glyph_w = sz * 0.75
        min_letter_w = max(8.0, measured_glyph_w + 4.0, sz * 0.85 + 3.0)
        return max(float(self.cell_w), min_letter_w)

    def _canvas_to_cell(self, x: int, y: int) -> tuple[int, int] | None:
        if x < self.name_col_w or y < self.header_h:
            return None
        eff_cw = self._effective_cell_w()
        col = int(self.scroll_x + (x - self.name_col_w) // eff_cw)
        row = int(self.scroll_y + (y - self.header_h) // self.cell_h)
        if 0 <= row < len(self.records):
            return row, max(0, col)
        return None

    def _select_row_with_modifiers(
        self, row: int, state: int, from_name_pane: bool = False
    ) -> None:
        shift_held = bool(state & 0x0001)
        ctrl_held = bool(state & 0x0004)

        if shift_held:
            lo = min(self.selection_anchor, row)
            hi = max(self.selection_anchor, row)
            self.selected_rows = set(range(lo, hi + 1))
            self._explicitly_deselected = False
        elif ctrl_held:
            # (2) Ctrl+Left Click on sequence name toggles selection (deselecting even if sole row)
            if row in self.selected_rows:
                self.selected_rows.remove(row)
                self._explicitly_deselected = len(self.selected_rows) == 0
            else:
                self.selected_rows.add(row)
                self._explicitly_deselected = False
            self.selection_anchor = row
        else:
            self.selected_rows = {row}
            self._explicitly_deselected = False
            self.selection_anchor = row
        self.cursor_row = row

    def _is_on_name_splitter(self, x: int) -> bool:
        return abs(x - self.name_col_w) <= self._splitter_hit_px

    def _clamp_name_col_width(self, proposed_w: int) -> int:
        cw = self.canvas.winfo_width()
        max_w = max(140, cw - 120) if cw > 260 else 600
        return max(80, min(max_w, proposed_w))

    # --- Inline Sequence Name Editing (two consecutive clicks, not double-click) ---

    def _start_inline_rename(self, row: int) -> None:
        if not (0 <= row < len(self.records)):
            return
        self._cancel_inline_rename(redraw=False)

        ch = max(100, self.canvas.winfo_height())
        vis_rows = max(1, (ch - self.header_h) // self.cell_h)
        if row < self.scroll_y:
            self.scroll_y = row
        elif row >= self.scroll_y + vis_rows:
            self.scroll_y = max(0, row - vis_rows + 1)
        self.redraw()

        y0 = self.header_h + (row - self.scroll_y) * self.cell_h
        rec = self.records[row]
        entry = tk.Entry(
            self.canvas,
            font=("TkDefaultFont", 9),
            bd=1,
            relief=tk.SOLID,
            bg="#ffffff",
            fg="#111111",
        )
        entry.insert(0, rec.name)
        entry.select_range(0, tk.END)
        entry.icursor(tk.END)

        win_id = self.canvas.create_window(
            4,
            y0 + 1,
            anchor=tk.NW,
            window=entry,
            width=max(40, self.name_col_w - 8),
            height=max(16, self.cell_h - 2),
        )
        self._rename_entry = entry
        self._rename_window_id = win_id
        self._rename_row = row
        self._hover_tooltip = None

        entry.bind("<Return>", lambda _e: self._commit_inline_rename(redraw=True))
        entry.bind("<KP_Enter>", lambda _e: self._commit_inline_rename(redraw=True))
        entry.bind("<Escape>", lambda _e: self._cancel_inline_rename(redraw=True))
        entry.bind("<FocusOut>", lambda _e: self._commit_inline_rename(redraw=True))
        entry.focus_set()

    def _reposition_inline_rename(self) -> None:
        if (
            self._rename_entry is None
            or self._rename_window_id is None
            or self._rename_row is None
        ):
            return
        row = self._rename_row
        y0 = self.header_h + (row - self.scroll_y) * self.cell_h
        self.canvas.coords(self._rename_window_id, 4, y0 + 1)
        self.canvas.itemconfigure(
            self._rename_window_id,
            width=max(40, self.name_col_w - 8),
            height=max(16, self.cell_h - 2),
        )

    def _commit_inline_rename(self, redraw: bool = True) -> None:
        entry = self._rename_entry
        win_id = self._rename_window_id
        row = self._rename_row
        if entry is None:
            return
        self._rename_entry = None
        self._rename_window_id = None
        self._rename_row = None

        new_name = entry.get().strip()
        try:
            if win_id is not None:
                self.canvas.delete(win_id)
            entry.destroy()
        except tk.TclError:
            pass

        if row is not None and 0 <= row < len(self.records) and new_name:
            if new_name != self.records[row].name:
                self._push_undo()
                self.records[row].name = new_name
                self.status_var.set(f"Renamed sequence to '{new_name}'.")

        self._last_name_click_row = None
        self.canvas.focus_set()
        if redraw:
            self.redraw()

    def _cancel_inline_rename(self, redraw: bool = True) -> None:
        entry = self._rename_entry
        win_id = self._rename_window_id
        if entry is None:
            return
        self._rename_entry = None
        self._rename_window_id = None
        self._rename_row = None
        try:
            if win_id is not None:
                self.canvas.delete(win_id)
            entry.destroy()
        except tk.TclError:
            pass
        self._last_name_click_row = None
        self.canvas.focus_set()
        if redraw:
            self.redraw()

    def _compute_hover_tooltip(self, x: int, y: int) -> tuple[int, int, str] | None:
        if not self.records or y < self.header_h:
            return None
        row = self.scroll_y + (y - self.header_h) // self.cell_h
        if not (0 <= row < len(self.records)):
            return None

        rec = self.records[row]
        if 0 <= x < self.name_col_w - self._splitter_hit_px:
            ungapped_len = sum(1 for ch in rec.seq if ch not in ("-", "."))
            aligned_len = len(rec)
            desc_part = f" ({rec.description})" if rec.description else ""
            if ungapped_len != aligned_len:
                tip = f"{rec.name}{desc_part} — Length: {ungapped_len} ({aligned_len} aligned)"
            else:
                tip = f"{rec.name}{desc_part} — Length: {ungapped_len}"
            return (x, y, tip)

        if x >= self.name_col_w:
            col = self.scroll_x + (x - self.name_col_w) // self.cell_w
            if 0 <= col < len(rec):
                ch_val = rec.seq[col]
                ungapped_pos = sum(1 for ch in rec.seq[: col + 1] if ch not in ("-", "."))
                if ch_val in ("-", "."):
                    tip = f"{rec.name} | Gap at col {col + 1} (ungapped pos: {ungapped_pos})"
                else:
                    tip = f"{rec.name} | Pos: {ungapped_pos} (col {col + 1}) | Residue: {ch_val}"
                return (x, y, tip)

        return None

    def _on_mouse_leave(self, _event) -> None:
        if self._hover_tooltip is not None or self._hovering_splitter:
            self._hover_tooltip = None
            self._hovering_splitter = False
            if not self._name_drag_active:
                self.canvas.configure(cursor="xterm")
            self.redraw()

    def _on_mouse_move(self, event) -> None:
        if self._resizing_name_pane or self._name_drag_active:
            return
        on_splitter = self._is_on_name_splitter(event.x)
        new_tooltip = None if on_splitter else self._compute_hover_tooltip(event.x, event.y)

        needs_redraw = False
        if on_splitter != self._hovering_splitter:
            self._hovering_splitter = on_splitter
            self.canvas.configure(
                cursor="sb_h_double_arrow" if on_splitter else "xterm"
            )
            needs_redraw = True

        if new_tooltip != self._hover_tooltip:
            self._hover_tooltip = new_tooltip
            needs_redraw = True

        if needs_redraw:
            self.redraw()

    def _on_mouse_down(self, event) -> None:
        if self._rename_entry is not None:
            self._commit_inline_rename(redraw=True)

        self.canvas.focus_set()
        if self._is_on_name_splitter(event.x):
            self._resizing_name_pane = True
            self._hover_tooltip = None
            self._last_name_click_row = None
            self.canvas.configure(cursor="sb_h_double_arrow")
            self.redraw()
            return

        # (5) Click in the top column ruler selects entire alignment column(s) across all sequences
        if event.x >= self.name_col_w and 0 <= event.y < self.header_h and self.records and self.max_cols > 0:
            raw_col = int(self.scroll_x + (event.x - self.name_col_w) // self._effective_cell_w())
            col = max(0, min(self.max_cols - 1, raw_col))
            shift_held = bool(event.state & 0x0001)
            if shift_held and self._col_header_drag_anchor is not None:
                c_anchor = self._col_header_drag_anchor
            else:
                c_anchor = col
                self._col_header_drag_anchor = col
            self.cursor_col = col
            self.block_selection = (
                0,
                len(self.records) - 1,
                min(c_anchor, col),
                max(c_anchor, col),
            )
            self._block_drag_anchor = None
            self.redraw()
            return

        if event.x < self.name_col_w and event.y >= self.header_h:
            row = self.scroll_y + (event.y - self.header_h) // self.cell_h
            if 0 <= row < len(self.records):
                shift_held = bool(event.state & 0x0001)
                ctrl_held = bool(event.state & 0x0004)
                now = time.monotonic()

                is_second_consecutive_click = (
                    not shift_held
                    and not ctrl_held
                    and self._last_name_click_row == row
                    and (now - self._last_name_click_time) > 0.35
                )

                self._select_row_with_modifiers(row, event.state, from_name_pane=True)
                self.block_selection = None
                self._block_drag_anchor = None
                self._col_header_drag_anchor = None

                if is_second_consecutive_click:
                    self._last_name_click_row = None
                    self._name_drag_start_row = None
                    self._start_inline_rename(row)
                    return

                self._last_name_click_row = row if (not shift_held and not ctrl_held) else None
                self._last_name_click_time = now

                self._name_drag_start_row = row
                self._name_drag_target_row = row
                self._name_drag_start_y = event.y
                self._name_drag_active = False
                self.redraw()
            return

        self._last_name_click_row = None
        self._col_header_drag_anchor = None
        cell = self._canvas_to_cell(event.x, event.y)
        if cell:
            row, col = cell
            shift_held = bool(event.state & 0x0001)
            if (
                shift_held
                and self.mode_var.get() == "edit"
                and self.max_cols > 0
            ):
                max_c = self.max_cols - 1
                r_anchor = max(0, min(len(self.records) - 1, self.cursor_row))
                c_anchor = max(0, min(max_c, self.cursor_col))
                c_target = max(0, min(max_c, col))
                self.block_selection = (
                    min(r_anchor, row),
                    max(r_anchor, row),
                    min(c_anchor, c_target),
                    max(c_anchor, c_target),
                )
                self._block_drag_anchor = (r_anchor, c_anchor)
                self.cursor_row = row
                self.cursor_col = c_target
                self.redraw()
                return

            self._select_row_with_modifiers(row, event.state, from_name_pane=False)
            if (
                self.mode_var.get() == "edit"
                and self.edit_mode_var.get() == "insert"
                and col < len(self.records[row])
            ):
                eff_cw = self._effective_cell_w()
                offset_in_cell = (event.x - self.name_col_w) % eff_cw
                self.cursor_col = col + (1 if offset_in_cell >= eff_cw / 2.0 else 0)
            else:
                self.cursor_col = col
            self.drag_origin = (row, col)
            self.block_selection = None
            if self.mode_var.get() == "slide":
                self._block_drag_anchor = None
                self._push_undo()
            else:
                if self.max_cols > 0:
                    self._block_drag_anchor = (row, min(self.max_cols - 1, col))
                else:
                    self._block_drag_anchor = None
            self.redraw()

    def _on_mouse_drag(self, event) -> None:
        if self._resizing_name_pane:
            new_w = self._clamp_name_col_width(event.x)
            if new_w != self.name_col_w:
                self.name_col_w = new_w
                self.redraw()
            return

        if self._name_drag_start_row is not None and self.records:
            if not self._name_drag_active and abs(event.y - self._name_drag_start_y) >= 5:
                self._name_drag_active = True
                self._last_name_click_row = None
                self._hover_tooltip = None
                self.canvas.configure(cursor="fleur")
            if self._name_drag_active:
                raw_row = self.scroll_y + (event.y - self.header_h) // self.cell_h
                target_row = max(0, min(len(self.records) - 1, raw_row))
                if target_row != self._name_drag_target_row:
                    self._name_drag_target_row = target_row
                self.redraw()
            return

        # (5) Column ruler drag extends multi-column selection across all sequences
        if self._col_header_drag_anchor is not None and self.records and self.max_cols > 0:
            raw_col = int(self.scroll_x + (event.x - self.name_col_w) // self._effective_cell_w())
            clamped_col = max(0, min(self.max_cols - 1, raw_col))
            c_anchor = self._col_header_drag_anchor
            self.cursor_col = clamped_col
            self.block_selection = (
                0,
                len(self.records) - 1,
                min(c_anchor, clamped_col),
                max(c_anchor, clamped_col),
            )
            self.redraw()
            return

        # (5) Grid drag selects rectangular block across adjacent sequences & columns
        if self.mode_var.get() == "edit" and self._block_drag_anchor is not None and self.records:
            anchor_row, anchor_col = self._block_drag_anchor
            if self.max_cols > 0:
                raw_row = self.scroll_y + (event.y - self.header_h) // self.cell_h
                raw_col = int(self.scroll_x + (event.x - self.name_col_w) // self._effective_cell_w())
                clamped_row = max(0, min(len(self.records) - 1, raw_row))
                clamped_col = max(0, min(self.max_cols - 1, raw_col))
                if (
                    clamped_row != anchor_row
                    or clamped_col != anchor_col
                    or self.block_selection is not None
                ):
                    self.cursor_row = clamped_row
                    self.cursor_col = clamped_col
                    self.block_selection = (
                        min(anchor_row, clamped_row),
                        max(anchor_row, clamped_row),
                        min(anchor_col, clamped_col),
                        max(anchor_col, clamped_col),
                    )
                    self.redraw()
            return

        if self.mode_var.get() != "slide" or not self.drag_origin:
            return
        cell = self._canvas_to_cell(event.x, event.y)
        if not cell:
            return
        orig_row, orig_col = self.drag_origin
        _, new_col = cell
        shift = new_col - orig_col
        if shift == 0:
            return

        rec = self.records[orig_row]
        if rec.locked:
            return

        if shift > 0:
            rec.seq[orig_col:orig_col] = ["-"] * shift
            self.drag_origin = (orig_row, new_col)
            self.cursor_col = new_col
        elif shift < 0:
            removable = 0
            idx = orig_col - 1
            while idx >= 0 and removable < abs(shift) and rec.seq[idx] == "-":
                removable += 1
                idx -= 1
            if removable > 0:
                del rec.seq[orig_col - removable : orig_col]
                self.drag_origin = (orig_row, orig_col - removable)
                self.cursor_col = orig_col - removable
        self.redraw()

    def _on_mouse_up(self, event) -> None:
        if self._resizing_name_pane:
            self._resizing_name_pane = False
            self._hovering_splitter = self._is_on_name_splitter(event.x)
            self.canvas.configure(
                cursor="sb_h_double_arrow" if self._hovering_splitter else "xterm"
            )
            self.redraw()

        if self._name_drag_start_row is not None:
            src_row = self._name_drag_start_row
            dst_row = self._name_drag_target_row
            was_dragging = self._name_drag_active
            self._name_drag_start_row = None
            self._name_drag_target_row = None
            self._name_drag_active = False
            if was_dragging:
                self.canvas.configure(cursor="xterm")
                if (
                    dst_row is not None
                    and 0 <= src_row < len(self.records)
                    and 0 <= dst_row < len(self.records)
                    and src_row != dst_row
                ):
                    self._push_undo()
                    ref_rec = (
                        self.records[self.reference_row]
                        if (
                            self.reference_row is not None
                            and 0 <= self.reference_row < len(self.records)
                        )
                        else None
                    )
                    moved = self.records.pop(src_row)
                    self.records.insert(dst_row, moved)
                    self.reference_row = (
                        self.records.index(ref_rec) if ref_rec is not None else None
                    )
                    self.cursor_row = dst_row
                    self.selected_rows = {dst_row}
                    self._explicitly_deselected = False
                    self.selection_anchor = dst_row
                    self.block_selection = None
                    self.status_var.set(f"Moved '{moved.name}' to row {dst_row + 1}.")
                self.redraw()

        self.drag_origin = None
        self._block_drag_anchor = None
        self._col_header_drag_anchor = None

    def _on_double_click(self, event) -> None:
        if event.y < self.header_h or not self.records:
            return
        row = self.scroll_y + (event.y - self.header_h) // self.cell_h
        if 0 <= row < len(self.records):
            self._last_name_click_row = None
            self.cursor_row = row
            self.selected_rows = {row}
            self._explicitly_deselected = False
            self.selection_anchor = row
            self.redraw()
            self.open_sequence_editor(row)

    def new_sequence(self) -> SequenceEditorWindow:
        """(4) Create a new sequence in the alignment and open the Sequence Editing window for it."""
        self._push_undo()
        existing_names = {r.name for r in self.records}
        new_name = self._unique_name_for_window("New_Sequence", existing_names)
        new_rec = SequenceRecord.from_str(new_name, "")
        if self.seq_type_var.get() == "AA":
            new_rec.is_toggled_protein = True

        insert_at = (
            min(len(self.records), self.cursor_row + 1) if self.records else 0
        )
        if self.reference_row is not None and insert_at <= self.reference_row:
            self.reference_row += 1
        self.records.insert(insert_at, new_rec)
        self.cursor_row = insert_at
        self.cursor_col = 0
        self.selected_rows = {insert_at}
        self._explicitly_deselected = False
        self.selection_anchor = insert_at
        self.block_selection = None
        self._update_window_title()
        self.redraw()
        self.status_var.set(f"Created new sequence '{new_name}'.")
        return self.open_sequence_editor(insert_at)

    def open_sequence_editor(self, row: int | None = None) -> SequenceEditorWindow | None:
        if not self.records:
            return None
        target_row = self.cursor_row if row is None else row
        if not (0 <= target_row < len(self.records)):
            return None

        target_rec = self.records[target_row]
        seq_type = (
            "AA"
            if (target_rec.is_toggled_protein or self.seq_type_var.get() == "AA")
            else "DNA"
        )

        def _on_editor_closed(updated_rec: SequenceRecord) -> None:
            if not self.winfo_exists():
                return
            if target_rec in self.records:
                idx = self.records.index(target_rec)
            elif 0 <= target_row < len(self.records):
                idx = target_row
            else:
                return

            cur = self.records[idx]
            changed = (
                cur.name != updated_rec.name
                or cur.seq != updated_rec.seq
                or cur.annotations != updated_rec.annotations
            )
            if changed:
                self._push_undo()
                self.records[idx] = updated_rec
                self._update_window_title()
                self.redraw()
                self.status_var.set(
                    f"Updated '{updated_rec.name}' from Sequence Editor ({len(updated_rec)} residues)."
                )

        return SequenceEditorWindow(
            self,
            record=target_rec,
            seq_type=seq_type,
            on_close_callback=_on_editor_closed,
        )

    def open_contig_assembler(
        self, initial_records: list[SequenceRecord] | None = None
    ) -> ContigAssemblyDialog:
        recs = initial_records if initial_records is not None else self.records
        return ContigAssemblyDialog(self, initial_records=recs)

    def open_sequence_print_export(self, row: int | None = None) -> SequencePrintExportWindow | None:
        if not self.records:
            return None
        target_row = self.cursor_row if row is None else row
        if not (0 <= target_row < len(self.records)):
            return None
        rec = self.records[target_row]
        is_prot = bool(rec.is_toggled_protein or not self._is_nucleic_acid_record(rec))
        return SequencePrintExportWindow(self, record=rec, is_protein=is_prot)

    def open_plasmid_map(self, row: int | None = None) -> PlasmidMapWindow | None:
        """Open Circular/Linear Plasmid & Feature Map for the selected nucleic acid sequence."""
        if not self.records:
            return None
        if row is not None and 0 <= row < len(self.records):
            target_row = row
        else:
            sel_rows = self._effective_selected_rows()
            target_row = sel_rows[0] if sel_rows else self.cursor_row

        if not (0 <= target_row < len(self.records)):
            return None

        rec = self.records[target_row]
        if not self._is_nucleic_acid_record(rec):
            messagebox.showwarning(
                "Nucleic Acid Required",
                f"Sequence '{rec.name}' is a protein sequence. Plasmid / feature schematics require a nucleic acid sequence.",
                parent=self,
            )
            return None

        def _jump_in_editor(bp_pos_1: int) -> None:
            ed = self.open_sequence_editor(target_row)
            if ed is not None:
                ed.jump_to_ungapped_position(bp_pos_1)

        return PlasmidMapWindow(
            self,
            record=rec,
            on_jump_to_position=_jump_in_editor,
        )

    def open_sorted_six_frame_translation(self, row: int | None = None) -> SortedSixFrameWindow | None:
        """(7) Run Sorted Six Frame Translation on the selected nucleic acid sequence."""
        if not self.records:
            return None
        if row is not None and 0 <= row < len(self.records):
            target_row = row
        else:
            sel_rows = self._effective_selected_rows()
            target_row = sel_rows[0] if sel_rows else self.cursor_row

        if not (0 <= target_row < len(self.records)):
            return None

        rec = self.records[target_row]
        if not self._is_nucleic_acid_record(rec):
            messagebox.showwarning(
                "Nucleic Acid Required",
                f"Sequence '{rec.name}' appears to be a protein sequence. "
                "Sorted Six Frame Translation requires a nucleic acid sequence.",
                parent=self,
            )
            return None

        dlg = SixFrameOptionsDialog(self, rec.name)
        self.wait_window(dlg)
        if dlg.result is None:
            return None

        init_mode, custom_codon, min_nt = dlg.result
        try:
            orfs = find_six_frame_orfs(
                rec.sequence_str,
                initiation_mode=init_mode,
                custom_start_codon=custom_codon,
                min_nt_length=min_nt,
            )
        except ValueError as exc:
            messagebox.showerror("Six Frame Translation Error", str(exc), parent=self)
            return None

        init_label = custom_codon if init_mode == "Other" else init_mode
        return SortedSixFrameWindow(
            source_window=self,
            source_record_name=rec.name,
            orfs=orfs,
            init_label=init_label,
            min_nt=min_nt,
        )

    def _on_right_click(self, event) -> None:
        if self._rename_entry is not None:
            self._commit_inline_rename(redraw=True)

        if not (0 <= event.x < self.name_col_w and event.y >= self.header_h):
            return
        row = self.scroll_y + (event.y - self.header_h) // self.cell_h
        if not (0 <= row < len(self.records)):
            return

        if row not in self.selected_rows:
            self.selected_rows = {row}
            self._explicitly_deselected = False
            self.selection_anchor = row
        self.cursor_row = row
        self.redraw()

        rec = self.records[row]
        menu = tk.Menu(self, tearoff=0)
        # (3) Add "Edit Sequence" action opening the Sequence editing window
        menu.add_command(
            label="Edit Sequence",
            command=lambda r=row: self.open_sequence_editor(r),
        )
        menu.add_separator()
        menu.add_command(label="Copy Sequence", command=self.copy_selected_sequences)
        menu.add_command(label="Cut Sequence", command=self.cut_selected_sequences)
        menu.add_command(label="Paste Sequence", command=self.paste_sequences)
        menu.add_command(label="Delete Sequence", command=self.delete_selected_seq)

        is_nuc = self._is_nucleic_acid_record(rec)
        if is_nuc or rec.is_toggled_protein:
            menu.add_separator()
            mut_state = tk.DISABLED if rec.locked else tk.NORMAL
            if rec.is_toggled_protein:
                menu.add_command(
                    label="Toggle Translation (Revert to Nucleic Acid)",
                    state=mut_state,
                    command=lambda r=row: self.toggle_translation_row(r),
                )
            else:
                menu.add_command(
                    label="Plasmid / Feature Map...",
                    command=lambda r=row: self.open_plasmid_map(r),
                )
                # (7) Sorted Six Frame Translation on nucleic acid sequence
                menu.add_command(
                    label="Sorted Six Frame Translation...",
                    command=lambda r=row: self.open_sorted_six_frame_translation(r),
                )
                menu.add_command(
                    label="Design Primers (Primer3)...",
                    command=lambda r=row: self.launch_tool_dialog("primer3_core", row=r),
                )
                menu.add_command(
                    label="Auto-Annotate Plasmid (pLannotate)...",
                    command=lambda r=row: self.launch_tool_dialog("plannotate", row=r),
                )
                menu.add_command(
                    label="NCBI Online BLAST...",
                    command=lambda r=row: self.launch_tool_dialog("ncbi_blast", row=r),
                )
                menu.add_separator()
                menu.add_command(
                    label="Reverse Complement",
                    state=mut_state,
                    command=lambda r=row: self.reverse_complement_row(r),
                )
                menu.add_command(
                    label="Complement",
                    state=mut_state,
                    command=lambda r=row: self.complement_row(r),
                )
                menu.add_command(
                    label="Reverse",
                    state=mut_state,
                    command=lambda r=row: self.reverse_row(r),
                )
                menu.add_command(
                    label="Toggle Translation",
                    state=mut_state,
                    command=lambda r=row: self.toggle_translation_row(r),
                )

        try:
            menu.tk_popup(event.x_root, event.y_root)
        finally:
            menu.grab_release()

    def _move_cursor(self, d_row: int, d_col: int) -> None:
        if not self.records:
            return
        self.cursor_row = max(0, min(len(self.records) - 1, self.cursor_row + d_row))
        self.cursor_col = max(0, min(max(0, self.max_cols), self.cursor_col + d_col))
        self.block_selection = None
        self._block_drag_anchor = None
        if d_row != 0:
            self.selected_rows = {self.cursor_row}
            self._explicitly_deselected = False
            self.selection_anchor = self.cursor_row
        self.redraw()

    def _on_space_key(self, event):
        if self._is_text_input_widget(event.widget):
            return None
        blk = self._normalized_block_selection()
        if blk is not None:
            r0, r1, c0, c1 = blk
            unlocked = [r for r in range(r0, r1 + 1) if not self.records[r].locked]
            if not unlocked:
                self.status_var.set("All sequences in selection are locked (Ctrl+L to unlock).")
                return "break"
            span_len = c1 - c0 + 1
            self._push_undo()
            if self.edit_mode_var.get() == "overwrite":
                # (5.2) Replace selection with gaps on space bar in overwrite mode
                for r in unlocked:
                    rec = self.records[r]
                    while len(rec.seq) <= c1:
                        rec.seq.append("-")
                    rec.seq[c0 : c1 + 1] = ["-"] * span_len
                self.cursor_col = c0
                self.redraw()
                self.status_var.set(
                    f"Replaced selection (rows {r0 + 1}–{r1 + 1}, cols {c0 + 1}–{c1 + 1}) with gaps."
                )
            else:
                # (5.3) Insert gaps in front of selection with length of selection in insert mode
                for r in unlocked:
                    rec = self.records[r]
                    while len(rec.seq) < c0:
                        rec.seq.append("-")
                    rec.seq[c0:c0] = ["-"] * span_len
                self.block_selection = (r0, r1, c0 + span_len, c1 + span_len)
                self.cursor_col = c0 + span_len
                self.redraw()
                self.status_var.set(
                    f"Inserted {span_len} gap(s) in front of selection across {len(unlocked)} sequence(s)."
                )
            return "break"

        if self.edit_mode_var.get() == "overwrite":
            self._apply_typed_char("-")
        else:
            self.insert_gap()
        return "break"

    def _apply_typed_char(self, ch: str) -> None:
        if not self.records or not (0 <= self.cursor_row < len(self.records)):
            return

        blk = self._normalized_block_selection()
        if blk is not None:
            r0, r1, c0, c1 = blk
            unlocked = [r for r in range(r0, r1 + 1) if not self.records[r].locked]
            if not unlocked:
                self.status_var.set("All sequences in selection are locked (Ctrl+L to unlock).")
                return
            self._push_undo()
            for r in unlocked:
                rec = self.records[r]
                while len(rec.seq) < c0:
                    rec.seq.append("-")
                rec.seq[c0 : c1 + 1] = [ch]
            self.cursor_row = r0
            self.cursor_col = c0 + 1
            self.block_selection = None
            self._block_drag_anchor = None
            self.redraw()
            return

        rec = self.records[self.cursor_row]
        if rec.locked:
            self.status_var.set(f"Sequence '{rec.name}' is locked (Ctrl+L to unlock).")
            return

        self._push_undo()
        if self.edit_mode_var.get() == "overwrite":
            while len(rec.seq) <= self.cursor_col:
                rec.seq.append("-")
            rec.seq[self.cursor_col] = ch
            self.cursor_col += 1
        else:
            while len(rec.seq) < self.cursor_col:
                rec.seq.append("-")
            rec.seq.insert(self.cursor_col, ch)
            self.cursor_col += 1

        self.redraw()

    def _on_char_key(self, event) -> None:
        if self._is_text_input_widget(event.widget):
            return
        if event.state & 0x0004:
            return
        if not event.char:
            return
        ch = event.char.upper()
        if not re.match(r"^[A-Z\*\-\.]$", ch):
            return
        self._apply_typed_char(ch)

    def insert_gap(self) -> None:
        if not self.records or not (0 <= self.cursor_row < len(self.records)):
            return
        rec = self.records[self.cursor_row]
        if rec.locked:
            self.status_var.set(f"Sequence '{rec.name}' is locked (Ctrl+L to unlock).")
            return
        self._push_undo()
        self.block_selection = None
        while len(rec.seq) < self.cursor_col:
            rec.seq.append("-")
        rec.seq.insert(self.cursor_col, "-")
        self.cursor_col += 1
        self.redraw()

    def delete_at_cursor(self) -> None:
        if not self.records or not (0 <= self.cursor_row < len(self.records)):
            return
        blk = self._normalized_block_selection()
        if blk is not None:
            self.delete_forward()
            return
        rec = self.records[self.cursor_row]
        if rec.locked:
            return
        if self.cursor_col <= 0 or self.cursor_col > len(rec):
            return
        self._push_undo()
        del rec.seq[self.cursor_col - 1]
        self.cursor_col -= 1
        self.redraw()

    def delete_forward(self) -> None:
        if not self.records or not (0 <= self.cursor_row < len(self.records)):
            return

        # (5.1) Delete selected columns / rectangular block across adjacent sequences
        blk = self._normalized_block_selection()
        if blk is not None:
            r0, r1, c0, c1 = blk
            unlocked = [r for r in range(r0, r1 + 1) if not self.records[r].locked]
            if not unlocked:
                self.status_var.set("All sequences in selection are locked (Ctrl+L to unlock).")
                return
            self._push_undo()
            for r in unlocked:
                rec = self.records[r]
                if c0 < len(rec):
                    del rec.seq[c0 : min(len(rec), c1 + 1)]
            self.cursor_row = r0
            self.cursor_col = c0
            self.block_selection = None
            self._block_drag_anchor = None
            self.redraw()
            self.status_var.set(
                f"Deleted cols {c0 + 1}–{c1 + 1} across {len(unlocked)} sequence(s)."
            )
            return

        rec = self.records[self.cursor_row]
        if rec.locked:
            return
        if self.cursor_col >= len(rec):
            return
        self._push_undo()
        del rec.seq[self.cursor_col]
        self.redraw()

    def toggle_lock_row(self) -> None:
        rows = self._effective_selected_rows()
        if not rows:
            return
        for r in rows:
            self.records[r].locked = not self.records[r].locked
        self.redraw()

    def rename_selected_seq(self) -> None:
        if not self.records:
            return
        self._start_inline_rename(self.cursor_row)

    def delete_selected_seq(self) -> str:
        rows = self._effective_selected_rows()
        if not rows:
            return "break"
        self._push_undo()
        ref_rec = (
            self.records[self.reference_row]
            if (self.reference_row is not None and 0 <= self.reference_row < len(self.records))
            else None
        )
        for r in reversed(rows):
            del self.records[r]
        if ref_rec is not None and ref_rec in self.records:
            self.reference_row = self.records.index(ref_rec)
        else:
            self.reference_row = None
        self.cursor_row = max(0, min(self.cursor_row, len(self.records) - 1))
        self.selected_rows = {self.cursor_row} if self.records else set()
        self._explicitly_deselected = False
        self.block_selection = None
        self._block_drag_anchor = None
        self._update_window_title()
        self.redraw()
        self.status_var.set(f"Deleted {len(rows)} sequence(s) from alignment.")
        return "break"

    def strip_all_gap_columns(self) -> None:
        if not self.records:
            return
        self._push_undo()
        n_cols = self.max_cols
        keep_cols = [
            c
            for c in range(n_cols)
            if any(c < len(r) and r.seq[c] not in ("-", ".") for r in self.records)
        ]
        for r in self.records:
            r.seq = [r.seq[c] for c in keep_cols if c < len(r)]
        self.block_selection = None
        self.redraw()

    def pad_sequences(self) -> None:
        if not self.records:
            return
        self._push_undo()
        n_cols = self.max_cols
        for r in self.records:
            if len(r) < n_cols:
                r.seq.extend(["-"] * (n_cols - len(r)))
        self.redraw()

    def reverse_complement_row(self, row: int) -> None:
        if not (0 <= row < len(self.records)):
            return
        rec = self.records[row]
        if rec.locked:
            self.status_var.set(f"Sequence '{rec.name}' is locked (Ctrl+L to unlock).")
            return
        self._push_undo()
        rec.reverse_complement()
        self.block_selection = None
        self.redraw()

    def complement_row(self, row: int) -> None:
        if not (0 <= row < len(self.records)):
            return
        rec = self.records[row]
        if rec.locked:
            self.status_var.set(f"Sequence '{rec.name}' is locked (Ctrl+L to unlock).")
            return
        self._push_undo()
        rec.complement()
        self.block_selection = None
        self.redraw()

    def reverse_row(self, row: int) -> None:
        if not (0 <= row < len(self.records)):
            return
        rec = self.records[row]
        if rec.locked:
            self.status_var.set(f"Sequence '{rec.name}' is locked (Ctrl+L to unlock).")
            return
        self._push_undo()
        rec.reverse()
        self.block_selection = None
        self.redraw()

    def toggle_translation_row(self, row: int) -> None:
        if not (0 <= row < len(self.records)):
            return
        rec = self.records[row]
        if rec.locked:
            self.status_var.set(f"Sequence '{rec.name}' is locked (Ctrl+L to unlock).")
            return
        self._push_undo()
        self.cursor_row = row
        self.cursor_col = rec.toggle_translation(self.cursor_col)
        self.block_selection = None
        if len(self.records) == 1:
            self.seq_type_var.set("AA" if rec.is_toggled_protein else "DNA")
        self.redraw()
        state_lbl = "translated to protein" if rec.is_toggled_protein else "reverted to nucleic acid"
        self.status_var.set(
            f"Sequence '{rec.name}' {state_lbl} (cursor at col {self.cursor_col + 1})."
        )

    def reverse_complement(self, all_seqs: bool = False) -> None:
        if not self.records:
            return
        self._push_undo()
        if all_seqs:
            targets = self.records
        else:
            targets = [self.records[r] for r in self._effective_selected_rows()]
        for r in targets:
            r.reverse_complement()
        self.block_selection = None
        self.redraw()

    def convert_t_u(self, src: str, dst: str) -> None:
        if not self.records:
            return
        self._push_undo()
        for r in self.records:
            if not r.locked:
                r.seq = [dst if c == src else c for c in r.seq]
        self.redraw()

    def translate_alignment(self, frame: int = 0) -> None:
        if not self.records:
            return
        self._push_undo()
        for r in self.records:
            r.translate(frame)
        self.seq_type_var.set("AA")
        self.cursor_col = 0
        self.block_selection = None
        self.redraw()

    def sort_by_name(self) -> None:
        if not self.records:
            return
        self._push_undo()
        ref_rec = (
            self.records[self.reference_row]
            if (self.reference_row is not None and 0 <= self.reference_row < len(self.records))
            else None
        )
        self.records.sort(key=lambda r: r.name.lower())
        self.reference_row = self.records.index(ref_rec) if ref_rec is not None else None
        self.block_selection = None
        self.redraw()

    def sort_by_column(self) -> None:
        if not self.records:
            return
        col = self.cursor_col
        self._push_undo()
        ref_rec = (
            self.records[self.reference_row]
            if (self.reference_row is not None and 0 <= self.reference_row < len(self.records))
            else None
        )
        self.records.sort(key=lambda r: r.seq[col] if col < len(r) else "~")
        self.reference_row = self.records.index(ref_rec) if ref_rec is not None else None
        self.block_selection = None
        self.redraw()

    def _apply_tool_annotations(
        self, ann_map: dict[str, list[SequenceAnnotation]]
    ) -> None:
        if not ann_map or not self.records:
            return
        self._push_undo()
        by_name = {r.name: r for r in self.records}
        added_total = 0
        for rec_name, new_anns in ann_map.items():
            target = by_name.get(rec_name)
            if target is None and len(self.records) == 1:
                target = self.records[0]
            if target is not None and not target.locked:
                for ann in new_anns:
                    target.annotations.append(ann.clone())
                    added_total += 1
        self.redraw()
        self.status_var.set(f"Applied {added_total} tool annotation(s) to alignment.")

    def launch_tool_dialog(
        self,
        tool_id: str,
        row: int | None = None,
        prefill_target: tuple[int, int] | None = None,
    ) -> ToolJobRunnerDialog | None:
        plugin = self.session.tool_registry.get(tool_id)
        if plugin is None:
            messagebox.showerror("Unknown Tool", f"Tool '{tool_id}' is not registered.", parent=self)
            return None

        if tool_id != "ucsc_api" and not self.records:
            messagebox.showinfo(
                plugin.display_name,
                "Load or create at least one sequence first.",
                parent=self,
            )
            return None

        target_row = self.cursor_row if row is None else row
        if tool_id == "primer3_core":
            init_cfg = None
            if prefill_target is not None:
                from ..tools.primer3_config import Primer3Config
                init_cfg = Primer3Config(targets=[prefill_target])
            dlg = Primer3OptionsDialog(
                self,
                records=self.records,
                default_row=target_row,
                initial_cfg=init_cfg,
            )
        else:
            dlg = ToolParameterDialog(
                self,
                tool_id=tool_id,
                title=f"PyBioEdit — {plugin.display_name}",
                records=self.records,
                default_row=target_row,
                prefill_target=prefill_target,
            )
        self.wait_window(dlg)
        if dlg.result_spec is None:
            return None

        def _open_new(recs: list[SequenceRecord], label: str) -> None:
            win = self.session.new_window(records=recs, current_file=None, load_demo=False)
            win.title(f"PyBioEdit — {label} ({len(recs)} seqs)")
            win.redraw()
            try:
                win.deiconify()
                win.lift()
                win.focus_force()
            except tk.TclError:
                pass

        return ToolJobRunnerDialog(
            self,
            plugin=plugin,
            spec=dlg.result_spec,
            preferences=self.session.preferences,
            on_apply_annotations=self._apply_tool_annotations,
            on_open_new_records=_open_new,
            on_append_records=self.append_records,
        )

    def run_external_aligner(self, tool_name: str) -> None:
        """(6) Run external CLI aligner (clustalo/mafft/muscle) and open the result in a new alignment window."""
        if len(self.records) < 2:
            messagebox.showinfo("Alignment", "At least two sequences are required.", parent=self)
            return

        exe = find_aligner_executable(
            tool_name, configured_path=self.session.preferences.get_tool_path(tool_name)
        )
        if not exe:
            bin_folder = get_external_bin_dir()
            exe = filedialog.askopenfilename(
                title=f"Locate {tool_name} executable (or place in {bin_folder})",
                initialdir=str(bin_folder) if bin_folder.is_dir() else None,
                parent=self,
            )
            if not exe:
                return

        self.status_var.set(f"Running {tool_name}...")
        snapshot_records = [r.clone() for r in self.records]
        cur_seq_type = self.seq_type_var.get()
        cur_shade = self.shade_var.get()

        def worker() -> None:
            try:
                aligned_recs = run_cli_aligner(snapshot_records, exe)
                meta_by_name = {
                    r.name: (
                        r.description,
                        r.notes,
                        [a.clone() for a in r.annotations],
                        r.is_toggled_protein,
                    )
                    for r in snapshot_records
                }
                for rec in aligned_recs:
                    if rec.name in meta_by_name:
                        desc, notes, anns, is_prot = meta_by_name[rec.name]
                        if not rec.description:
                            rec.description = desc
                        rec.notes = notes
                        rec.annotations = anns
                        rec.is_toggled_protein = is_prot

                def open_in_new_window() -> None:
                    new_win = self.session.new_window(
                        records=aligned_recs,
                        current_file=None,
                        load_demo=False,
                    )
                    new_win.seq_type_var.set(cur_seq_type)
                    new_win.shade_var.set(cur_shade)
                    new_win.title(
                        f"PyBioEdit — {tool_name} Alignment ({len(aligned_recs)} seqs)"
                    )
                    new_win.redraw()
                    new_win.status_var.set(
                        f"Aligned {len(aligned_recs)} sequences via {tool_name}."
                    )
                    try:
                        new_win.deiconify()
                        new_win.lift()
                        new_win.focus_force()
                    except tk.TclError:
                        pass
                    if self.winfo_exists():
                        self.status_var.set(
                            f"{tool_name} finished — opened aligned result in new window."
                        )

                self.after(0, open_in_new_window)
            except Exception as exc:
                err_msg = str(exc) or exc.__class__.__name__

                def show_err(msg: str = err_msg) -> None:
                    if self.winfo_exists():
                        self.status_var.set(f"{tool_name} failed.")
                        messagebox.showerror("Aligner Error", msg, parent=self)

                self.after(0, show_err)

        threading.Thread(target=worker, daemon=True).start()

    def show_entropy_plot(self) -> None:
        if not self.records:
            return
        entropies = compute_shannon_entropy(self.records)
        n_cols = len(entropies)

        win = tk.Toplevel(self)
        win.title("Positional Entropy H(x) — BioEdit Conservation Profile")
        win.geometry("820x340")
        cv = tk.Canvas(win, bg="#ffffff")
        cv.pack(fill=tk.BOTH, expand=True)

        def draw_plot(_e=None) -> None:
            cv.delete("all")
            w, h_px = cv.winfo_width(), cv.winfo_height()
            pad_l, pad_r, pad_t, pad_b = 50, 20, 25, 40
            plot_w = max(1, w - pad_l - pad_r)
            plot_h = max(1, h_px - pad_t - pad_b)
            max_h = max(max(entropies, default=1.0), 2.0)

            cv.create_line(pad_l, pad_t, pad_l, pad_t + plot_h, fill="#333333")
            cv.create_line(
                pad_l, pad_t + plot_h, pad_l + plot_w, pad_t + plot_h, fill="#333333"
            )
            cv.create_text(
                22, pad_t + plot_h / 2, text="H(x) bits", angle=90, font=("TkDefaultFont", 9)
            )
            cv.create_text(
                pad_l + plot_w / 2, h_px - 14, text="Alignment Position", font=("TkDefaultFont", 9)
            )

            bar_w = max(1.0, plot_w / max(1, n_cols))
            for i, val in enumerate(entropies):
                x0 = pad_l + i * bar_w
                x1 = x0 + max(1.0, bar_w - 0.5)
                y1 = pad_t + plot_h
                y0 = y1 - (val / max_h) * plot_h
                cv.create_rectangle(x0, y0, x1, y1, fill="#1565c0", outline="")

        cv.bind("<Configure>", draw_plot)

    def new_alignment(self) -> PyBioEditWindow:
        """Open a fresh empty alignment in a new window without closing existing windows."""
        return self.session.new_window(records=[], current_file=None, load_demo=False)

    def open_preferences(self) -> None:
        """Open the modal User Preferences dialog and apply updates live across open windows."""
        PreferencesDialog(
            self,
            self.session.preferences,
            on_apply=self.session.apply_preferences,
        )

    def apply_preferences(self, prefs: UserPreferences) -> None:
        """Apply updated UserPreferences to this window's layout, colors, menus, and keybindings."""
        apply_hidpi_scaling(self.session.root, ui_scale=prefs.ui_scale, auto_hidpi=prefs.auto_hidpi)
        self.cell_w = prefs.default_cell_w
        self.cell_h = prefs.default_cell_h
        self.shade_var.set(prefs.default_shade_mode)
        self.threshold_var.set(prefs.consensus_threshold)
        self._build_menu()
        self._bind_shortcuts()
        self.redraw()
        self.status_var.set(f"Preferences applied (Theme: {prefs.ui_theme}, Palette: {prefs.nuc_scheme}).")

    def toggle_selected_topology(self) -> None:
        """Toggle linear vs circular topology for selected sequence(s)."""
        targets = sorted(self.selected_rows) if self.selected_rows else (
            [self.cursor_row] if (0 <= self.cursor_row < len(self.records)) else []
        )
        if not targets:
            return
        self._push_undo()
        for idx in targets:
            if 0 <= idx < len(self.records) and not self.records[idx].locked:
                self.records[idx].toggle_topology()
        self.redraw()
        first = self.records[targets[0]]
        self.status_var.set(f"Set topology of '{first.name}' to {first.topology}.")

    def open_file(self) -> PyBioEditWindow | None:
        """Open a saved alignment or sequence file in a new window."""
        path = filedialog.askopenfilename(
            title="Open Sequence / Alignment File in New Window",
            filetypes=[
                (
                    "All Supported Sequence Files",
                    "*.fa *.fasta *.fas *.fna *.faa *.aln *.gb *.gbk *.genbank *.embl *.dna *.fq *.fastq *.fastq.gz *.sto *.nex *.nexus *.phy",
                ),
                ("SnapGene Constructs", "*.dna"),
                ("GenBank / EMBL", "*.gb *.gbk *.genbank *.embl"),
                ("FASTA / FASTQ", "*.fa *.fasta *.fas *.fq *.fastq *.fastq.gz"),
                ("Multiple Alignments", "*.aln *.sto *.nex *.nexus *.phy"),
                ("All Files", "*.*"),
            ],
            parent=self,
        )
        if not path:
            return None
        try:
            recs = read_sequence_file(path)
        except Exception as exc:
            messagebox.showerror("Open Error", str(exc), parent=self)
            return None
        if not recs:
            messagebox.showwarning("Empty File", "No sequences found in file.", parent=self)
            return None
        win = self.session.new_window(records=recs, current_file=path, load_demo=False)
        ann_count = sum(len(r.annotations) for r in recs)
        circ_count = sum(1 for r in recs if r.is_circular)
        extra = []
        if ann_count > 0:
            extra.append(f"{ann_count} annotation(s)")
        if circ_count > 0:
            extra.append(f"{circ_count} circular")
        suffix = f" ({', '.join(extra)})" if extra else ""
        win.status_var.set(
            f"Opened {os.path.basename(path)} — {len(recs)} seq(s){suffix}."
        )
        return win

    def import_file(self) -> None:
        path = filedialog.askopenfilename(
            title="Append Sequences into Current Window",
            filetypes=[
                (
                    "All Supported Sequence Files",
                    "*.fa *.fasta *.fas *.fna *.faa *.aln *.gb *.gbk *.genbank *.embl *.dna *.fq *.fastq *.fastq.gz *.sto *.nex *.nexus *.phy",
                ),
                ("SnapGene Constructs", "*.dna"),
                ("GenBank / EMBL", "*.gb *.gbk *.genbank *.embl"),
                ("All Files", "*.*"),
            ],
            parent=self,
        )
        if not path:
            return
        try:
            recs = read_sequence_file(path)
        except Exception as exc:
            messagebox.showerror("Import Error", str(exc), parent=self)
            return
        if recs:
            self._push_undo()
            self.records.extend(recs)
            self._update_window_title()
            self.redraw()
            ann_count = sum(len(r.annotations) for r in recs)
            self.status_var.set(
                f"Imported {len(recs)} sequence(s) ({ann_count} annotation(s)) from {os.path.basename(path)}."
            )

    def import_clipboard(self) -> None:
        self.paste_sequences()

    def save_file(self) -> None:
        if not self.current_file:
            self.save_file_as()
            return
        self._write_to_path(self.current_file)

    def save_file_as(self) -> None:
        path = filedialog.asksaveasfilename(
            title="Save Alignment / Sequences",
            defaultextension=".fasta",
            filetypes=[
                ("FASTA", "*.fasta"),
                ("GenBank (with annotations & topology)", "*.gb"),
                ("GenBank (.gbk)", "*.gbk"),
                ("SnapGene Construct (.dna)", "*.dna"),
                ("EMBL Flat File (.embl)", "*.embl"),
                ("Clustal (.aln)", "*.aln"),
                ("Stockholm (.sto)", "*.sto"),
                ("NEXUS (.nex)", "*.nex"),
                ("FASTQ (.fastq)", "*.fastq"),
            ],
            parent=self,
        )
        if not path:
            return
        self.current_file = path
        self._update_window_title()
        self._write_to_path(path)

    def _write_to_path(self, path: str) -> None:
        write_sequence_file(path, self.records, seq_type=self.seq_type_var.get())
        self.status_var.set(f"Saved: {path}")

    def export_svg(self) -> None:
        if not self.records:
            return
        path = filedialog.asksaveasfilename(
            title="Export Vector SVG Figure",
            defaultextension=".svg",
            filetypes=[("SVG Vector", "*.svg")],
            parent=self,
        )
        if not path:
            return
        svg_text = render_alignment_svg(
            self.records,
            seq_type=self.seq_type_var.get(),
            shade_mode=self._normalized_shade_mode(),
            threshold=self.threshold_var.get(),
            reference_row=self.reference_row,
        )
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(svg_text)
        self.status_var.set(f"Exported SVG: {path}")


class PyBioEditApp(PyBioEditWindow):
    """Backward-compatible single-call entry point launching the initial PyBioEdit window."""

    def __init__(self, session: PyBioEditSession | None = None):
        active_session = session if session is not None else PyBioEditSession()
        super().__init__(active_session, load_demo=True)
        active_session.windows.append(self)

    def mainloop(self, n: int = 0) -> None:
        self.session.root.mainloop(n)
