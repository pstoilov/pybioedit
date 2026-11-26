"""Parameter forms, async job monitor, and results viewer for local CLI & online API tools."""

from __future__ import annotations

import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from typing import Any, Callable

import csv
import re

from ..config.preferences import UserPreferences
from ..constants import ANNOTATION_COLOR_PALETTE
from ..models import SequenceAnnotation, SequenceRecord
from ..tools.base import (
    BaseToolPlugin,
    ToolCancelledError,
    ToolJobResult,
    ToolJobSpec,
)
from ..tools.local_blast import BlastHspDetail, parse_blast_xml_hsp_details
from ..tools.remote.ncbi_blast import (
    HttpRequester,
    fetch_ncbi_subject_record,
    fetch_ncbi_subject_records,
)
from ..tools.remote.ucsc_api import (
    HttpJsonFetcher,
    UcscTrackInfo,
    fetch_ucsc_genome_tracks,
    parse_ucsc_region,
)


class ToolParameterDialog(tk.Toplevel):
    """Modal configuration form tailored to Local BLAST+, Primer3, pLannotate, NCBI BLAST, or UCSC API."""

    def __init__(
        self,
        parent: tk.Misc,
        tool_id: str,
        title: str,
        records: list[SequenceRecord],
        default_row: int = 0,
        prefill_target: tuple[int, int] | None = None,
    ):
        super().__init__(parent)
        self.title(title)
        self.resizable(False, False)
        self.transient(parent)
        self.grab_set()

        self.tool_id = tool_id
        self.records = records
        self.result_spec: ToolJobSpec | None = None

        outer = ttk.Frame(self, padding=14)
        outer.pack(fill=tk.BOTH, expand=True)

        self._seq_names = [f"{i + 1}: {r.name}" for i, r in enumerate(records)]
        init_idx = max(0, min(len(records) - 1, default_row)) if records else 0
        self.target_seq_var = tk.StringVar(
            value=self._seq_names[init_idx] if self._seq_names else ""
        )

        row = 0
        if tool_id != "ucsc_api" and self._seq_names:
            ttk.Label(outer, text="Target / Query Sequence:").grid(
                row=row, column=0, sticky=tk.W, pady=4, padx=(0, 10)
            )
            ttk.Combobox(
                outer,
                textvariable=self.target_seq_var,
                values=self._seq_names,
                width=34,
                state="readonly",
            ).grid(row=row, column=1, columnspan=2, sticky=tk.EW, pady=4)
            row += 1

        self._vars: dict[str, tk.Variable] = {}

        if tool_id == "blastn":
            self._vars["program"] = tk.StringVar(value="blastn")
            self._vars["db_path"] = tk.StringVar(value="")
            self._vars["evalue"] = tk.StringVar(value="1e-3")
            self._vars["min_identity"] = tk.StringVar(value="70.0")
            self._vars["max_target_seqs"] = tk.StringVar(value="25")

            ttk.Label(outer, text="BLAST Program:").grid(row=row, column=0, sticky=tk.W, pady=4)
            ttk.Combobox(
                outer,
                textvariable=self._vars["program"],
                values=["blastn", "blastp", "blastx", "tblastn", "tblastx"],
                width=14,
                state="readonly",
            ).grid(row=row, column=1, sticky=tk.W, pady=4)
            row += 1

            ttk.Label(outer, text="BLAST Database (blank = other seqs):").grid(
                row=row, column=0, sticky=tk.W, pady=4, padx=(0, 10)
            )
            ttk.Entry(outer, textvariable=self._vars["db_path"], width=28).grid(
                row=row, column=1, sticky=tk.EW, pady=4
            )
            ttk.Button(
                outer,
                text="Browse...",
                width=9,
                command=self._browse_blast_db,
            ).grid(row=row, column=2, padx=(6, 0), pady=4)
            row += 1

            ttk.Label(outer, text="E-value Cutoff:").grid(row=row, column=0, sticky=tk.W, pady=4)
            ttk.Entry(outer, textvariable=self._vars["evalue"], width=14).grid(
                row=row, column=1, sticky=tk.W, pady=4
            )
            row += 1

            ttk.Label(outer, text="Min Identity (%):").grid(row=row, column=0, sticky=tk.W, pady=4)
            ttk.Entry(outer, textvariable=self._vars["min_identity"], width=14).grid(
                row=row, column=1, sticky=tk.W, pady=4
            )
            row += 1

            ttk.Label(outer, text="Max Hits:").grid(row=row, column=0, sticky=tk.W, pady=4)
            ttk.Entry(outer, textvariable=self._vars["max_target_seqs"], width=14).grid(
                row=row, column=1, sticky=tk.W, pady=4
            )
            row += 1

        elif tool_id == "primer3_core":
            t_s = str(prefill_target[0]) if prefill_target is not None else ""
            t_e = str(prefill_target[1]) if prefill_target is not None else ""
            seq_len = records[init_idx].ungapped_length if records else 500
            self._vars["target_start"] = tk.StringVar(value=t_s)
            self._vars["target_end"] = tk.StringVar(value=t_e)
            self._vars["opt_tm"] = tk.StringVar(value="60.0")
            self._vars["min_tm"] = tk.StringVar(value="57.0")
            self._vars["max_tm"] = tk.StringVar(value="63.0")
            self._vars["opt_size"] = tk.StringVar(value="20")
            self._vars["product_min"] = tk.StringVar(value="100")
            self._vars["product_max"] = tk.StringVar(value=str(max(150, seq_len)))
            self._vars["num_return"] = tk.StringVar(value="5")

            ttk.Label(outer, text="Target Region Start (optional):").grid(
                row=row, column=0, sticky=tk.W, pady=4
            )
            ttk.Entry(outer, textvariable=self._vars["target_start"], width=14).grid(
                row=row, column=1, sticky=tk.W, pady=4
            )
            row += 1

            ttk.Label(outer, text="Target Region End (optional):").grid(
                row=row, column=0, sticky=tk.W, pady=4
            )
            ttk.Entry(outer, textvariable=self._vars["target_end"], width=14).grid(
                row=row, column=1, sticky=tk.W, pady=4
            )
            row += 1

            ttk.Label(outer, text="Optimal Tm (C):").grid(row=row, column=0, sticky=tk.W, pady=4)
            ttk.Entry(outer, textvariable=self._vars["opt_tm"], width=14).grid(
                row=row, column=1, sticky=tk.W, pady=4
            )
            row += 1

            ttk.Label(outer, text="Min / Max Tm (C):").grid(row=row, column=0, sticky=tk.W, pady=4)
            tm_box = ttk.Frame(outer)
            tm_box.grid(row=row, column=1, sticky=tk.W, pady=4)
            ttk.Entry(tm_box, textvariable=self._vars["min_tm"], width=7).pack(side=tk.LEFT)
            ttk.Label(tm_box, text=" to ").pack(side=tk.LEFT)
            ttk.Entry(tm_box, textvariable=self._vars["max_tm"], width=7).pack(side=tk.LEFT)
            row += 1

            ttk.Label(outer, text="Optimal Primer Length (nt):").grid(
                row=row, column=0, sticky=tk.W, pady=4
            )
            ttk.Entry(outer, textvariable=self._vars["opt_size"], width=14).grid(
                row=row, column=1, sticky=tk.W, pady=4
            )
            row += 1

            ttk.Label(outer, text="Amplicon Size Range (bp):").grid(
                row=row, column=0, sticky=tk.W, pady=4
            )
            prod_box = ttk.Frame(outer)
            prod_box.grid(row=row, column=1, sticky=tk.W, pady=4)
            ttk.Entry(prod_box, textvariable=self._vars["product_min"], width=7).pack(side=tk.LEFT)
            ttk.Label(prod_box, text=" – ").pack(side=tk.LEFT)
            ttk.Entry(prod_box, textvariable=self._vars["product_max"], width=7).pack(side=tk.LEFT)
            row += 1

            ttk.Label(outer, text="Primer Pairs to Return:").grid(
                row=row, column=0, sticky=tk.W, pady=4
            )
            ttk.Entry(outer, textvariable=self._vars["num_return"], width=14).grid(
                row=row, column=1, sticky=tk.W, pady=4
            )
            row += 1

        elif tool_id == "plannotate":
            is_circ = records[init_idx].is_circular if records else True
            self._vars["force_circular"] = tk.BooleanVar(value=is_circ)
            ttk.Checkbutton(
                outer,
                text="Treat construct as circular plasmid",
                variable=self._vars["force_circular"],
            ).grid(row=row, column=0, columnspan=2, sticky=tk.W, pady=6)
            row += 1

        elif tool_id == "ncbi_blast":
            self._vars["program"] = tk.StringVar(value="blastn")
            self._vars["database"] = tk.StringVar(value="nt")
            self._vars["evalue"] = tk.StringVar(value="1e-3")
            self._vars["min_identity"] = tk.StringVar(value="70.0")
            self._vars["max_target_seqs"] = tk.StringVar(value="20")

            ttk.Label(outer, text="BLAST Program:").grid(row=row, column=0, sticky=tk.W, pady=4)
            ttk.Combobox(
                outer,
                textvariable=self._vars["program"],
                values=["blastn", "blastp", "blastx", "tblastn", "tblastx"],
                width=14,
                state="readonly",
            ).grid(row=row, column=1, sticky=tk.W, pady=4)
            row += 1

            ttk.Label(outer, text="NCBI Database:").grid(row=row, column=0, sticky=tk.W, pady=4)
            ttk.Combobox(
                outer,
                textvariable=self._vars["database"],
                values=["nt", "nr", "refseq_select_rna", "refseq_protein", "swissprot", "pdb"],
                width=22,
            ).grid(row=row, column=1, sticky=tk.W, pady=4)
            row += 1

            ttk.Label(outer, text="E-value Cutoff:").grid(row=row, column=0, sticky=tk.W, pady=4)
            ttk.Entry(outer, textvariable=self._vars["evalue"], width=14).grid(
                row=row, column=1, sticky=tk.W, pady=4
            )
            row += 1

            ttk.Label(outer, text="Min Identity (%):").grid(row=row, column=0, sticky=tk.W, pady=4)
            ttk.Entry(outer, textvariable=self._vars["min_identity"], width=14).grid(
                row=row, column=1, sticky=tk.W, pady=4
            )
            row += 1

            ttk.Label(outer, text="Max Hits:").grid(row=row, column=0, sticky=tk.W, pady=4)
            ttk.Entry(outer, textvariable=self._vars["max_target_seqs"], width=14).grid(
                row=row, column=1, sticky=tk.W, pady=4
            )
            row += 1

        elif tool_id == "ucsc_api":
            self._vars["genome"] = tk.StringVar(value="hg38")
            self._vars["region"] = tk.StringVar(value="chr11:5225464-5227071")
            self._vars["is_zero_based"] = tk.BooleanVar(value=False)

            self._ucsc_selected_tracks: list[str] = ["ncbiRefSeq"]
            self._ucsc_available_tracks: list[UcscTrackInfo] = []
            self._ucsc_filtered_tracks: list[UcscTrackInfo] = []
            self._ucsc_track_filter_var = tk.StringVar(value="")
            self._ucsc_manual_track_var = tk.StringVar(value="")
            self._ucsc_status_var = tk.StringVar(
                value="Click 'Load Tracks' to search available UCSC tracks for this genome."
            )
            self._ucsc_loading_tracks = False

            ttk.Label(outer, text="Genome Assembly:").grid(row=row, column=0, sticky=tk.W, pady=4)
            genome_row = ttk.Frame(outer)
            genome_row.grid(row=row, column=1, columnspan=2, sticky=tk.EW, pady=4)
            ttk.Combobox(
                genome_row,
                textvariable=self._vars["genome"],
                values=["hg38", "hg19", "mm39", "mm10", "rn7", "danRer11", "dm6", "ce11", "sacCer3"],
                width=14,
            ).pack(side=tk.LEFT)
            self._ucsc_load_btn = ttk.Button(
                genome_row,
                text="Load Tracks",
                command=self.load_ucsc_tracks,
            )
            self._ucsc_load_btn.pack(side=tk.LEFT, padx=(6, 0))
            row += 1

            ttk.Label(outer, text="Region (chrom:start-end):").grid(
                row=row, column=0, sticky=tk.W, pady=4
            )
            ttk.Entry(outer, textvariable=self._vars["region"], width=30).grid(
                row=row, column=1, columnspan=2, sticky=tk.EW, pady=4
            )
            row += 1

            ttk.Checkbutton(
                outer,
                text="Start position is 0-based (BED / UCSC API native)",
                variable=self._vars["is_zero_based"],
            ).grid(row=row, column=0, columnspan=3, sticky=tk.W, pady=(2, 6))
            row += 1

            sel_frame = ttk.LabelFrame(outer, text="Selected Annotation Tracks", padding=(6, 4))
            sel_frame.grid(row=row, column=0, columnspan=3, sticky=tk.NSEW, pady=4)
            sel_list_f = ttk.Frame(sel_frame)
            sel_list_f.pack(side=tk.TOP, fill=tk.BOTH, expand=True)
            self._ucsc_sel_listbox = tk.Listbox(sel_list_f, height=4, selectmode=tk.EXTENDED, exportselection=False)
            sel_vbar = ttk.Scrollbar(sel_list_f, orient=tk.VERTICAL, command=self._ucsc_sel_listbox.yview)
            self._ucsc_sel_listbox.configure(yscrollcommand=sel_vbar.set)
            self._ucsc_sel_listbox.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
            sel_vbar.pack(side=tk.RIGHT, fill=tk.Y)

            sel_btns = ttk.Frame(sel_frame)
            sel_btns.pack(side=tk.TOP, fill=tk.X, pady=(4, 0))
            ttk.Entry(sel_btns, textvariable=self._ucsc_manual_track_var, width=18).pack(
                side=tk.LEFT, padx=(0, 4)
            )
            ttk.Button(sel_btns, text="Add Track ID", command=self._add_ucsc_manual_track).pack(
                side=tk.LEFT, padx=(0, 6)
            )
            ttk.Button(sel_btns, text="Remove Selected", command=self._remove_selected_ucsc_tracks).pack(
                side=tk.LEFT, padx=(0, 4)
            )
            ttk.Button(sel_btns, text="Clear", command=self._clear_ucsc_tracks).pack(side=tk.LEFT)
            self._refresh_ucsc_selected_listbox()
            row += 1

            search_frame = ttk.LabelFrame(outer, text="Search Available UCSC Tracks", padding=(6, 4))
            search_frame.grid(row=row, column=0, columnspan=3, sticky=tk.NSEW, pady=4)
            filter_row = ttk.Frame(search_frame)
            filter_row.pack(side=tk.TOP, fill=tk.X, pady=(0, 4))
            ttk.Label(filter_row, text="Filter:").pack(side=tk.LEFT, padx=(0, 4))
            ttk.Entry(filter_row, textvariable=self._ucsc_track_filter_var, width=28).pack(
                side=tk.LEFT, fill=tk.X, expand=True
            )
            self._ucsc_track_filter_var.trace_add("write", lambda *_a: self._filter_ucsc_tracks())

            avail_list_f = ttk.Frame(search_frame)
            avail_list_f.pack(side=tk.TOP, fill=tk.BOTH, expand=True)
            self._ucsc_avail_listbox = tk.Listbox(
                avail_list_f, height=6, width=54, selectmode=tk.EXTENDED, exportselection=False
            )
            avail_vbar = ttk.Scrollbar(
                avail_list_f, orient=tk.VERTICAL, command=self._ucsc_avail_listbox.yview
            )
            self._ucsc_avail_listbox.configure(yscrollcommand=avail_vbar.set)
            self._ucsc_avail_listbox.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
            avail_vbar.pack(side=tk.RIGHT, fill=tk.Y)
            self._ucsc_avail_listbox.bind("<Double-1>", lambda _e: self._add_selected_available_ucsc_tracks())

            avail_btns = ttk.Frame(search_frame)
            avail_btns.pack(side=tk.TOP, fill=tk.X, pady=(4, 0))
            ttk.Button(
                avail_btns,
                text="Add Selected Track(s)",
                command=self._add_selected_available_ucsc_tracks,
            ).pack(side=tk.LEFT)
            ttk.Label(avail_btns, textvariable=self._ucsc_status_var).pack(
                side=tk.LEFT, padx=(8, 0)
            )
            row += 1

        btn_row = ttk.Frame(outer)
        btn_row.grid(row=row, column=0, columnspan=3, sticky=tk.E, pady=(12, 0))
        ttk.Button(btn_row, text="Cancel", width=10, command=self.destroy).pack(
            side=tk.RIGHT, padx=(6, 0)
        )
        ttk.Button(btn_row, text="Run", width=12, command=self._on_submit).pack(side=tk.RIGHT)

        self.bind("<Return>", lambda _e: self._on_submit())
        self.bind("<Escape>", lambda _e: self.destroy())
        self.update_idletasks()
        self._center_over_parent(parent)

    def _center_over_parent(self, parent: tk.Misc) -> None:
        try:
            px, py = parent.winfo_rootx(), parent.winfo_rooty()
            pw, ph = parent.winfo_width(), parent.winfo_height()
            w, h = self.winfo_width(), self.winfo_height()
            self.geometry(f"+{max(20, px + (pw - w) // 2)}+{max(20, py + (ph - h) // 2)}")
        except tk.TclError:
            pass

    def _refresh_ucsc_selected_listbox(self) -> None:
        lb = getattr(self, "_ucsc_sel_listbox", None)
        if lb is None:
            return
        lb.delete(0, tk.END)
        for trk in self._ucsc_selected_tracks:
            lb.insert(tk.END, trk)

    def _add_ucsc_track_id(self, track_id: str) -> None:
        tid = (track_id or "").strip()
        if tid and tid not in self._ucsc_selected_tracks:
            self._ucsc_selected_tracks.append(tid)
            self._refresh_ucsc_selected_listbox()

    def _add_ucsc_manual_track(self) -> None:
        raw = self._ucsc_manual_track_var.get().strip()
        if not raw:
            return
        for part in raw.split(","):
            self._add_ucsc_track_id(part)
        self._ucsc_manual_track_var.set("")

    def _remove_selected_ucsc_tracks(self) -> None:
        lb = getattr(self, "_ucsc_sel_listbox", None)
        if lb is None:
            return
        sel = sorted(lb.curselection(), reverse=True)
        for idx in sel:
            if 0 <= idx < len(self._ucsc_selected_tracks):
                self._ucsc_selected_tracks.pop(idx)
        self._refresh_ucsc_selected_listbox()

    def _clear_ucsc_tracks(self) -> None:
        self._ucsc_selected_tracks.clear()
        self._refresh_ucsc_selected_listbox()

    def _filter_ucsc_tracks(self) -> None:
        lb = getattr(self, "_ucsc_avail_listbox", None)
        if lb is None:
            return
        q = self._ucsc_track_filter_var.get().strip().lower()
        if not q:
            self._ucsc_filtered_tracks = list(self._ucsc_available_tracks)
        else:
            self._ucsc_filtered_tracks = [
                t
                for t in self._ucsc_available_tracks
                if q in t.track_id.lower()
                or q in t.short_label.lower()
                or q in t.long_label.lower()
                or q in t.group.lower()
            ]
        lb.delete(0, tk.END)
        for t in self._ucsc_filtered_tracks:
            grp = f" [{t.group}]" if t.group else ""
            lb.insert(tk.END, f"{t.track_id} — {t.short_label}{grp}")

    def _add_selected_available_ucsc_tracks(self) -> None:
        lb = getattr(self, "_ucsc_avail_listbox", None)
        if lb is None:
            return
        for idx in lb.curselection():
            if 0 <= idx < len(self._ucsc_filtered_tracks):
                self._add_ucsc_track_id(self._ucsc_filtered_tracks[idx].track_id)

    def load_ucsc_tracks(
        self,
        fetcher: HttpJsonFetcher | None = None,
        sync: bool = False,
    ) -> list[UcscTrackInfo]:
        """Load available annotation tracks from UCSC `/list/tracks` for the selected genome."""
        if getattr(self, "_ucsc_loading_tracks", False):
            return []
        genome = str(self._vars["genome"].get()).strip()
        if not genome:
            self._ucsc_status_var.set("Enter a genome assembly first (e.g. hg38).")
            return []

        self._ucsc_loading_tracks = True
        self._ucsc_status_var.set(f"Loading tracks for {genome}...")
        try:
            self._ucsc_load_btn.configure(state=tk.DISABLED)
        except Exception:
            pass

        def _finish(tracks: list[UcscTrackInfo], err: str | None = None) -> None:
            self._ucsc_loading_tracks = False
            try:
                self._ucsc_load_btn.configure(state=tk.NORMAL)
            except Exception:
                pass
            if err is not None:
                self._ucsc_status_var.set(f"Track load failed: {err}")
                return
            self._ucsc_available_tracks = tracks
            self._filter_ucsc_tracks()
            self._ucsc_status_var.set(f"Loaded {len(tracks)} track(s) for {genome}.")

        if sync:
            try:
                tracks = fetch_ucsc_genome_tracks(genome, fetcher=fetcher, use_cache=fetcher is None)
                _finish(tracks)
                return tracks
            except Exception as exc:
                _finish([], err=str(exc))
                return []

        def worker() -> None:
            try:
                tracks = fetch_ucsc_genome_tracks(genome, fetcher=fetcher, use_cache=fetcher is None)
                if self.winfo_exists():
                    self.after(0, lambda t=tracks: _finish(t))
            except Exception as exc:
                if self.winfo_exists():
                    self.after(0, lambda m=str(exc): _finish([], err=m))

        threading.Thread(target=worker, daemon=True).start()
        return []

    def _browse_blast_db(self) -> None:
        path = filedialog.askopenfilename(
            title="Select BLAST Database File (.nin / .pin / .nsq / .psq)",
            parent=self,
        )
        if path:
            # Strip trailing BLAST index suffix (.nin, .nsq, .nhr, .pin, .psq, .phr)
            for ext in (".nin", ".nsq", ".nhr", ".pin", ".psq", ".phr", ".ndb", ".pdb"):
                if path.lower().endswith(ext):
                    path = path[: -len(ext)]
                    break
            self._vars["db_path"].set(path)

    def _selected_record_index(self) -> int:
        val = self.target_seq_var.get()
        if ":" in val:
            prefix = val.split(":", 1)[0].strip()
            if prefix.isdigit():
                return max(0, min(len(self.records) - 1, int(prefix) - 1))
        return 0

    def _on_submit(self) -> None:
        params: dict[str, Any] = {}
        try:
            if self.tool_id in ("blastn", "ncbi_blast"):
                params["program"] = str(self._vars["program"].get()).strip()
                if "db_path" in self._vars:
                    params["db_path"] = str(self._vars["db_path"].get()).strip()
                if "database" in self._vars:
                    params["database"] = str(self._vars["database"].get()).strip()
                params["evalue"] = float(str(self._vars["evalue"].get()).strip())
                params["min_identity"] = float(str(self._vars["min_identity"].get()).strip())
                params["max_target_seqs"] = int(str(self._vars["max_target_seqs"].get()).strip())
            elif self.tool_id == "primer3_core":
                ts = str(self._vars["target_start"].get()).strip()
                te = str(self._vars["target_end"].get()).strip()
                if ts and te:
                    params["target_start"] = int(ts)
                    params["target_end"] = int(te)
                params["opt_tm"] = float(str(self._vars["opt_tm"].get()).strip())
                params["min_tm"] = float(str(self._vars["min_tm"].get()).strip())
                params["max_tm"] = float(str(self._vars["max_tm"].get()).strip())
                params["opt_size"] = int(str(self._vars["opt_size"].get()).strip())
                params["product_min"] = int(str(self._vars["product_min"].get()).strip())
                params["product_max"] = int(str(self._vars["product_max"].get()).strip())
                params["num_return"] = int(str(self._vars["num_return"].get()).strip())
            elif self.tool_id == "plannotate":
                params["force_circular"] = bool(self._vars["force_circular"].get())
            elif self.tool_id == "ucsc_api":
                genome = str(self._vars["genome"].get()).strip()
                if not genome:
                    raise ValueError("Genome assembly is required.")
                region_str = str(self._vars["region"].get()).strip()
                is_zero_based = bool(self._vars["is_zero_based"].get())
                # Validate region format and coordinate bounds before closing dialog
                parse_ucsc_region(region_str, is_zero_based=is_zero_based)
                params["genome"] = genome
                params["region"] = region_str
                params["is_zero_based"] = is_zero_based
                params["tracks"] = list(getattr(self, "_ucsc_selected_tracks", []))
        except ValueError as exc:
            messagebox.showwarning("Invalid Parameter", f"Please check input values: {exc}", parent=self)
            return

        self.result_spec = ToolJobSpec(
            tool_id=self.tool_id,
            records=[r.clone() for r in self.records],
            params=params,
            target_record_index=self._selected_record_index(),
        )
        self.destroy()


def format_blast_hsp_alignment(hsp: BlastHspDetail, width: int = 60) -> str:
    """Format a BLAST HSP pairwise alignment into wrapped Query/Midline/Subject blocks."""
    qseq = hsp.qseq or ""
    hseq = hsp.hseq or ""
    mid = hsp.midline or ""
    total_len = max(len(qseq), len(hseq), len(mid))
    if total_len == 0:
        return "(No pairwise alignment sequence data available in BLAST XML.)"

    qseq = qseq.ljust(total_len)
    hseq = hseq.ljust(total_len)
    mid = mid.ljust(total_len)

    q_step = -1 if hsp.q_from > hsp.q_to else 1
    h_step = -1 if hsp.h_from > hsp.h_to else 1
    q_cur = hsp.q_from
    h_cur = hsp.h_from

    block_w = max(20, int(width))
    lines: list[str] = []
    for offset in range(0, total_len, block_w):
        q_chunk = qseq[offset : offset + block_w]
        m_chunk = mid[offset : offset + block_w]
        h_chunk = hseq[offset : offset + block_w]

        q_non_gap = sum(1 for ch in q_chunk if ch not in ("-", " "))
        h_non_gap = sum(1 for ch in h_chunk if ch not in ("-", " "))

        q_start = q_cur
        q_end = q_cur + q_step * max(0, q_non_gap - 1) if q_non_gap > 0 else q_cur
        h_start = h_cur
        h_end = h_cur + h_step * max(0, h_non_gap - 1) if h_non_gap > 0 else h_cur

        lines.append(f"Query  {q_start:>7d}  {q_chunk}  {q_end}")
        lines.append(f"       {'':>7s}  {m_chunk}")
        lines.append(f"Sbjct  {h_start:>7d}  {h_chunk}  {h_end}")
        lines.append("")

        if q_non_gap > 0:
            q_cur = q_end + q_step
        if h_non_gap > 0:
            h_cur = h_end + h_step

    return "\n".join(lines).rstrip() + "\n"


class BlastAlignmentViewerDialog(tk.Toplevel):
    """Scrollable pairwise Query-Subject alignment viewer with annotated subject retrieval."""

    def __init__(
        self,
        parent: tk.Misc,
        hsp: BlastHspDetail,
        program: str = "blastn",
        preferences: UserPreferences | None = None,
        on_open_new_records: Callable[[list[SequenceRecord], str], None] | None = None,
        on_append_records: Callable[[list[SequenceRecord]], None] | None = None,
        requester: HttpRequester | None = None,
    ):
        super().__init__(parent)
        self.hsp = hsp
        self.program = program
        self.preferences = preferences
        self.on_open_new_records = on_open_new_records
        self.on_append_records = on_append_records
        self._requester = requester
        self._fetching = False

        acc_label = hsp.hit_accession or hsp.hit_id or "Subject"
        self.title(f"BLAST Alignment — {hsp.query_name} vs {acc_label}")
        self.geometry("820x460")
        self.minsize(640, 320)

        header = ttk.Frame(self, padding=(10, 8))
        header.pack(side=tk.TOP, fill=tk.X)
        ttk.Label(
            header,
            text=f"Subject: {acc_label} — {hsp.hit_def[:100]}",
            font=("TkDefaultFont", 9, "bold"),
        ).pack(anchor=tk.W)
        ttk.Label(
            header,
            text=(
                f"Query: {hsp.query_name} ({hsp.q_from}..{hsp.q_to})  |  "
                f"Subject Span: {hsp.h_from}..{hsp.h_to} ({hsp.strand})  |  "
                f"Identity: {hsp.pct_identity:.1f}% ({hsp.identity}/{hsp.align_len})  |  "
                f"E-value: {hsp.evalue:.2e}  |  Bit Score: {hsp.bit_score:.1f}"
            ),
        ).pack(anchor=tk.W, pady=(2, 0))

        body = ttk.Frame(self, padding=(10, 4))
        body.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.aln_text = tk.Text(
            body,
            font=("Courier New", 10),
            bg="#f8f9fa",
            wrap=tk.NONE,
        )
        vbar = ttk.Scrollbar(body, orient=tk.VERTICAL, command=self.aln_text.yview)
        hbar = ttk.Scrollbar(body, orient=tk.HORIZONTAL, command=self.aln_text.xview)
        self.aln_text.configure(yscrollcommand=vbar.set, xscrollcommand=hbar.set)
        self.aln_text.grid(row=0, column=0, sticky="nsew")
        vbar.grid(row=0, column=1, sticky="ns")
        hbar.grid(row=1, column=0, sticky="ew")
        body.rowconfigure(0, weight=1)
        body.columnconfigure(0, weight=1)

        self.aln_text.insert("1.0", format_blast_hsp_alignment(hsp))
        self.aln_text.configure(state=tk.DISABLED)

        self.status_var = tk.StringVar(value="Ready")
        ttk.Label(
            self,
            textvariable=self.status_var,
            relief=tk.SUNKEN,
            anchor=tk.W,
            padding=(8, 3),
        ).pack(side=tk.BOTTOM, fill=tk.X)

        actions = ttk.Frame(self, padding=(10, 6))
        actions.pack(side=tk.BOTTOM, fill=tk.X)

        self.retrieve_new_btn = ttk.Button(
            actions,
            text="Retrieve Annotated Subject (New Window)",
            command=lambda: self.retrieve_annotated_subject(open_in_new_window=True),
        )
        self.retrieve_new_btn.pack(side=tk.LEFT, padx=(0, 6))

        if self.on_append_records is not None:
            self.retrieve_append_btn = ttk.Button(
                actions,
                text="Retrieve & Append to Alignment",
                command=lambda: self.retrieve_annotated_subject(open_in_new_window=False),
            )
            self.retrieve_append_btn.pack(side=tk.LEFT, padx=(0, 6))
        else:
            self.retrieve_append_btn = None

        ttk.Button(actions, text="Copy Alignment", command=self._copy_alignment).pack(
            side=tk.LEFT, padx=(0, 6)
        )
        ttk.Button(actions, text="Close", width=10, command=self.destroy).pack(side=tk.RIGHT)

    def _copy_alignment(self) -> None:
        text = self.aln_text.get("1.0", tk.END)
        self.clipboard_clear()
        self.clipboard_append(text)
        self.status_var.set("Copied pairwise alignment to clipboard.")

    def _set_fetching_state(self, busy: bool) -> None:
        self._fetching = busy
        state = tk.DISABLED if busy else tk.NORMAL
        try:
            self.retrieve_new_btn.configure(state=state)
            if self.retrieve_append_btn is not None:
                self.retrieve_append_btn.configure(state=state)
        except tk.TclError:
            pass

    def _deliver_fetched_record(self, rec: SequenceRecord, open_in_new_window: bool) -> None:
        self._set_fetching_state(False)
        title = f"NCBI Subject: {rec.name}"
        if open_in_new_window and self.on_open_new_records is not None:
            self.on_open_new_records([rec], title)
            self.status_var.set(
                f"Retrieved {rec.name} ({len(rec.annotations)} annotation(s)) into new window."
            )
        elif self.on_append_records is not None:
            self.on_append_records([rec])
            self.status_var.set(
                f"Retrieved {rec.name} ({len(rec.annotations)} annotation(s)) and appended to alignment."
            )
        elif self.on_open_new_records is not None:
            self.on_open_new_records([rec], title)
            self.status_var.set(
                f"Retrieved {rec.name} ({len(rec.annotations)} annotation(s)) into new window."
            )

    def retrieve_annotated_subject(
        self,
        open_in_new_window: bool = True,
        requester: HttpRequester | None = None,
        sync: bool = False,
    ) -> SequenceRecord | None:
        """Fetch the full annotated subject sequence from NCBI EFetch and add the BLAST hit annotation."""
        if self._fetching:
            return None
        req_fn = requester or self._requester
        acc = self.hsp.hit_accession or self.hsp.hit_id or "Subject"
        self._set_fetching_state(True)
        self.status_var.set(f"Retrieving annotated subject {acc} from NCBI...")

        if sync:
            try:
                rec = fetch_ncbi_subject_record(
                    self.hsp,
                    program=self.program,
                    prefs=self.preferences,
                    requester=req_fn,
                )
                self._deliver_fetched_record(rec, open_in_new_window)
                return rec
            except Exception as exc:
                self._set_fetching_state(False)
                self.status_var.set(f"Retrieval failed: {exc}")
                messagebox.showerror("NCBI Retrieval Failed", str(exc), parent=self)
                return None

        def worker() -> None:
            try:
                rec = fetch_ncbi_subject_record(
                    self.hsp,
                    program=self.program,
                    prefs=self.preferences,
                    requester=req_fn,
                )
                if self.winfo_exists():
                    self.after(0, lambda r=rec: self._deliver_fetched_record(r, open_in_new_window))
            except Exception as exc:
                if self.winfo_exists():
                    def _on_err(msg=str(exc)) -> None:
                        self._set_fetching_state(False)
                        self.status_var.set(f"Retrieval failed: {msg}")
                        messagebox.showerror("NCBI Retrieval Failed", msg, parent=self)
                    self.after(0, _on_err)

        threading.Thread(target=worker, daemon=True).start()
        return None


class ToolJobRunnerDialog(tk.Toplevel):
    """Non-blocking background job monitor with cancellation, tabular output, and import actions."""

    def __init__(
        self,
        parent: tk.Misc,
        plugin: BaseToolPlugin,
        spec: ToolJobSpec,
        preferences: UserPreferences,
        on_apply_annotations: Callable[[dict[str, list[SequenceAnnotation]]], None] | None = None,
        on_open_new_records: Callable[[list[SequenceRecord], str], None] | None = None,
        on_append_records: Callable[[list[SequenceRecord]], None] | None = None,
    ):
        super().__init__(parent)
        self.plugin = plugin
        self.spec = spec
        self.preferences = preferences
        self.on_apply_annotations = on_apply_annotations
        self.on_open_new_records = on_open_new_records
        self.on_append_records = on_append_records

        self._cancel_event = threading.Event()
        self.job_result: ToolJobResult | None = None
        self._tree: ttk.Treeview | None = None
        self._blast_hsps: list[BlastHspDetail] = []
        self._subject_fetching: bool = False

        self.title(f"PyBioEdit — {plugin.display_name}")
        self.geometry("920x480")
        self.minsize(720, 360)
        self.protocol("WM_DELETE_WINDOW", self._on_close)

        top = ttk.Frame(self, padding=(10, 8))
        top.pack(side=tk.TOP, fill=tk.X)

        self.status_var = tk.StringVar(value=f"Starting {plugin.display_name}...")
        ttk.Label(
            top,
            textvariable=self.status_var,
            font=("TkDefaultFont", 9, "bold"),
        ).pack(side=tk.LEFT)

        self.cancel_btn = ttk.Button(
            top, text="Cancel Job", width=12, command=self._on_cancel_job
        )
        self.cancel_btn.pack(side=tk.RIGHT)

        self.progress = ttk.Progressbar(self, mode="indeterminate")
        self.progress.pack(side=tk.TOP, fill=tk.X, padx=10, pady=(0, 6))
        self.progress.start(12)

        self.table_container = ttk.Frame(self, padding=(10, 4))
        self.table_container.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.action_bar = ttk.Frame(self, padding=(10, 8))
        self.action_bar.pack(side=tk.BOTTOM, fill=tk.X)

        ttk.Button(self.action_bar, text="Close", width=10, command=self._on_close).pack(
            side=tk.RIGHT
        )

        self._start_worker()

    def _start_worker(self) -> None:
        def progress_cb(msg: str) -> None:
            if self.winfo_exists():
                self.after(0, lambda m=msg: self.status_var.set(m) if self.winfo_exists() else None)

        def worker() -> None:
            try:
                res = self.plugin.run(
                    spec=self.spec,
                    prefs=self.preferences,
                    cancel_event=self._cancel_event,
                    progress_cb=progress_cb,
                )
                if self.winfo_exists():
                    self.after(0, lambda r=res: self._on_finished(r))
            except ToolCancelledError as exc:
                msg = str(exc)
                if self.winfo_exists():
                    self.after(0, lambda m=msg: self._on_error(m, cancelled=True))
            except Exception as exc:
                msg = str(exc) or exc.__class__.__name__
                if self.winfo_exists():
                    self.after(0, lambda m=msg: self._on_error(m, cancelled=False))

        threading.Thread(target=worker, daemon=True).start()

    def _on_cancel_job(self) -> None:
        self._cancel_event.set()
        self.cancel_btn.configure(state=tk.DISABLED)
        self.status_var.set("Cancelling job...")

    def _on_close(self) -> None:
        self._cancel_event.set()
        self.destroy()

    def _on_error(self, message: str, cancelled: bool = False) -> None:
        if not self.winfo_exists():
            return
        self.progress.stop()
        self.cancel_btn.configure(state=tk.DISABLED)
        self.status_var.set(message if cancelled else f"Failed: {message.splitlines()[0]}")
        if not cancelled:
            messagebox.showerror(f"{self.plugin.display_name} Error", message, parent=self)

    def _on_finished(self, result: ToolJobResult) -> None:
        if not self.winfo_exists():
            return
        self.job_result = result
        self.progress.stop()
        self.cancel_btn.configure(state=tk.DISABLED)
        self.status_var.set(result.summary or f"{self.plugin.display_name} completed.")

        if result.columns:
            tree = ttk.Treeview(
                self.table_container,
                columns=result.columns,
                show="headings",
                selectmode="extended",
            )
            self._tree = tree
            for col in result.columns:
                tree.heading(col, text=col)
                tree.column(col, width=110, anchor=tk.W)
            for idx, row_vals in enumerate(result.tabular_rows):
                tree.insert("", tk.END, iid=str(idx), values=row_vals)

            vbar = ttk.Scrollbar(
                self.table_container, orient=tk.VERTICAL, command=tree.yview
            )
            hbar = ttk.Scrollbar(
                self.table_container, orient=tk.HORIZONTAL, command=tree.xview
            )
            tree.configure(yscrollcommand=vbar.set, xscrollcommand=hbar.set)
            tree.grid(row=0, column=0, sticky="nsew")
            vbar.grid(row=0, column=1, sticky="ns")
            hbar.grid(row=1, column=0, sticky="ew")
            self.table_container.rowconfigure(0, weight=1)
            self.table_container.columnconfigure(0, weight=1)

            if self.plugin.tool_id in ("ncbi_blast", "blastn") and result.raw_stdout:
                try:
                    evalue = float(self.spec.params.get("evalue", 1e-3))
                    min_id = float(self.spec.params.get("min_identity", 0.0))
                    self._blast_hsps = parse_blast_xml_hsp_details(
                        result.raw_stdout,
                        max_evalue=evalue,
                        min_identity_pct=min_id,
                    )
                except Exception:
                    self._blast_hsps = []
                if self._blast_hsps:
                    tree.bind("<Double-1>", lambda _e: self.open_selected_blast_alignment())

        is_blast_tool = self.plugin.tool_id in ("ncbi_blast", "blastn")
        total_anns = sum(len(v) for v in result.added_annotations.values())
        if total_anns > 0 and self.on_apply_annotations is not None and not is_blast_tool:
            ttk.Button(
                self.action_bar,
                text="Apply Selected Set(s) to Sequence",
                command=lambda: self._trigger_apply_annotations(result.added_annotations),
            ).pack(side=tk.LEFT, padx=(0, 8))

        if result.tabular_rows and self.plugin.tool_id == "primer3_core":
            ttk.Button(
                self.action_bar,
                text="Export Primers/Probes as Sequences",
                command=lambda: self._export_primer3_sequences(result),
            ).pack(side=tk.LEFT, padx=(0, 8))

        if self._blast_hsps:
            ttk.Button(
                self.action_bar,
                text="View Alignment...",
                command=self.open_selected_blast_alignment,
            ).pack(side=tk.LEFT, padx=(0, 8))
            if self.on_apply_annotations is not None:
                ttk.Button(
                    self.action_bar,
                    text="Annotate Query with Selected Hit Position(s)",
                    command=self.annotate_query_with_selected_hits,
                ).pack(side=tk.LEFT, padx=(0, 8))
            if self.plugin.tool_id == "ncbi_blast":
                ttk.Button(
                    self.action_bar,
                    text="Retrieve Selected Subject(s)...",
                    command=self.retrieve_selected_blast_subjects,
                ).pack(side=tk.LEFT, padx=(0, 8))

        if result.columns and result.tabular_rows:
            ttk.Button(
                self.action_bar,
                text="Export Table (TSV/CSV)",
                command=lambda: self._export_table_delimited(result),
            ).pack(side=tk.LEFT, padx=(0, 8))

        if result.new_records:
            if self.on_open_new_records is not None:
                ttk.Button(
                    self.action_bar,
                    text=f"Open {len(result.new_records)} Sequence(s) in New Window",
                    command=lambda: self.on_open_new_records(
                        result.new_records, self.plugin.display_name
                    ),
                ).pack(side=tk.LEFT, padx=(0, 8))
            if self.on_append_records is not None:
                ttk.Button(
                    self.action_bar,
                    text="Append to Current Alignment",
                    command=lambda: self.on_append_records(result.new_records),
                ).pack(side=tk.LEFT, padx=(0, 8))

    def _selected_set_numbers(self, result: ToolJobResult) -> set[int]:
        if self._tree is None:
            return set()
        sel_iids = list(self._tree.selection())
        nums: set[int] = set()
        for iid in sel_iids:
            try:
                r_idx = int(iid)
                if 0 <= r_idx < len(result.tabular_rows):
                    nums.add(int(result.tabular_rows[r_idx][0]))
            except (ValueError, IndexError):
                pass
        return nums

    def _filter_annotations_by_selected_sets(
        self, ann_map: dict[str, list[SequenceAnnotation]], selected_sets: set[int]
    ) -> dict[str, list[SequenceAnnotation]]:
        filtered: dict[str, list[SequenceAnnotation]] = {}
        for rec_name, anns in ann_map.items():
            matched: list[SequenceAnnotation] = []
            for ann in anns:
                m = re.search(r"\[Set#(\d+)\]", ann.notes or "")
                if m and int(m.group(1)) in selected_sets:
                    matched.append(ann)
            if matched:
                filtered[rec_name] = matched
        return filtered

    def _trigger_apply_annotations(
        self, ann_map: dict[str, list[SequenceAnnotation]]
    ) -> None:
        if self.on_apply_annotations is None or self.job_result is None:
            return
        selected_sets = self._selected_set_numbers(self.job_result)
        if not selected_sets:
            messagebox.showinfo(
                "No Set Selected",
                "Select one or more primer/probe set rows in the table first.",
                parent=self,
            )
            return
        sub_map = self._filter_annotations_by_selected_sets(ann_map, selected_sets)
        self.on_apply_annotations(sub_map)
        total = sum(len(v) for v in sub_map.values())
        self.status_var.set(
            f"Applied {total} annotation(s) from set(s) {sorted(selected_sets)}."
        )

    def _build_primer3_sequence_records(self, result: ToolJobResult) -> list[SequenceRecord]:
        selected_sets = self._selected_set_numbers(result)
        target_rows = [
            r for r in result.tabular_rows
            if (not selected_sets or int(r[0]) in selected_sets)
        ]
        seq_name = (
            self.spec.records[self.spec.target_record_index].name
            if self.spec.records
            else "Template"
        )
        out_recs: list[SequenceRecord] = []
        for row in target_rows:
            set_num = row[0]
            fwd_raw = str(row[2] or "").replace("[", "").replace("]", "").strip()
            rev_raw = str(row[6] or "").replace("[", "").replace("]", "").strip()
            probe_raw = str(row[10] or "").replace("[", "").replace("]", "").strip()
            if fwd_raw and fwd_raw != "-":
                out_recs.append(
                    SequenceRecord.from_str(
                        f"{seq_name}_Set{set_num}_Fwd",
                        fwd_raw,
                        description=f"Primer3 Set {set_num} Forward primer (Tm={row[3]}C)",
                    )
                )
            if rev_raw and rev_raw != "-":
                out_recs.append(
                    SequenceRecord.from_str(
                        f"{seq_name}_Set{set_num}_Rev",
                        rev_raw,
                        description=f"Primer3 Set {set_num} Reverse primer (Tm={row[7]}C)",
                    )
                )
            if probe_raw and probe_raw != "-":
                out_recs.append(
                    SequenceRecord.from_str(
                        f"{seq_name}_Set{set_num}_Probe",
                        probe_raw,
                        description=f"Primer3 Set {set_num} Probe (Tm={row[11]}C, GC={row[12]})",
                    )
                )
        return out_recs

    def _export_primer3_sequences(self, result: ToolJobResult) -> None:
        recs = self._build_primer3_sequence_records(result)
        if not recs:
            messagebox.showinfo("No Oligos", "No primer or probe sequences available to export.", parent=self)
            return
        if self.on_append_records is not None:
            self.on_append_records(recs)
            self.status_var.set(f"Exported {len(recs)} oligo sequence(s) to alignment.")
        elif self.on_open_new_records is not None:
            self.on_open_new_records(recs, "Primer3 Oligos")

    def _export_table_delimited(self, result: ToolJobResult) -> None:
        path = filedialog.asksaveasfilename(
            title="Export Primer3 Results Table",
            defaultextension=".tsv",
            initialfile="primer3_results.tsv",
            filetypes=[("Tab-Separated Values (*.tsv)", "*.tsv"), ("Comma-Separated Values (*.csv)", "*.csv")],
            parent=self,
        )
        if not path:
            return
        delim = "," if path.lower().endswith(".csv") else "\t"
        with open(path, "w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh, delimiter=delim)
            writer.writerow(result.columns)
            for row in result.tabular_rows:
                writer.writerow(row)
        self.status_var.set(f"Exported results table to {path}.")

    def _selected_blast_hsps(self) -> list[BlastHspDetail]:
        if not self._blast_hsps:
            return []
        if self._tree is None:
            return []
        sel = self._tree.selection()
        chosen: list[BlastHspDetail] = []
        for iid in sel:
            try:
                idx = int(iid)
            except ValueError:
                continue
            if 0 <= idx < len(self._blast_hsps):
                chosen.append(self._blast_hsps[idx])
        return chosen

    def open_selected_blast_alignment(
        self,
        requester: HttpRequester | None = None,
    ) -> BlastAlignmentViewerDialog | None:
        """Open the pairwise Query-Subject alignment viewer for the selected BLAST hit."""
        selected = self._selected_blast_hsps()
        if not selected:
            if not self._blast_hsps:
                messagebox.showinfo(
                    "No Alignment Data",
                    "No BLAST HSP alignment data is available for this job.",
                    parent=self,
                )
                return None
            hsp = self._blast_hsps[0]
        else:
            hsp = selected[0]

        program = str(self.spec.params.get("program") or "blastn").strip().lower()
        return BlastAlignmentViewerDialog(
            self,
            hsp=hsp,
            program=program,
            preferences=self.preferences,
            on_open_new_records=self.on_open_new_records,
            on_append_records=self.on_append_records,
            requester=requester,
        )

    def retrieve_selected_blast_subjects(
        self,
        open_in_new_window: bool = True,
        requester: HttpRequester | None = None,
        sync: bool = False,
    ) -> list[SequenceRecord]:
        """Retrieve annotated subject sequences for one or more selected BLAST hits."""
        if self._subject_fetching:
            return []
        selected = self._selected_blast_hsps()
        if not selected:
            messagebox.showinfo(
                "No Hit Selected",
                "Select one or more BLAST result rows to retrieve their annotated subject sequences.",
                parent=self,
            )
            return []

        program = str(self.spec.params.get("program") or "blastn").strip().lower()
        self._subject_fetching = True
        self.status_var.set(f"Retrieving {len(selected)} selected subject sequence(s) from NCBI...")

        def _deliver(recs: list[SequenceRecord]) -> None:
            self._subject_fetching = False
            if not recs:
                self.status_var.set("No subject sequences retrieved.")
                return
            label = f"NCBI BLAST Subjects ({len(recs)})"
            if open_in_new_window and self.on_open_new_records is not None:
                self.on_open_new_records(recs, label)
                self.status_var.set(
                    f"Retrieved {len(recs)} annotated subject sequence(s) into a new window."
                )
            elif self.on_append_records is not None:
                self.on_append_records(recs)
                self.status_var.set(
                    f"Retrieved {len(recs)} annotated subject sequence(s) and appended to alignment."
                )
            elif self.on_open_new_records is not None:
                self.on_open_new_records(recs, label)
                self.status_var.set(
                    f"Retrieved {len(recs)} annotated subject sequence(s) into a new window."
                )

        if sync:
            try:
                recs = fetch_ncbi_subject_records(
                    selected,
                    program=program,
                    prefs=self.preferences,
                    requester=requester,
                )
                _deliver(recs)
                return recs
            except Exception as exc:
                self._subject_fetching = False
                self.status_var.set(f"Subject retrieval failed: {exc}")
                messagebox.showerror("NCBI Retrieval Failed", str(exc), parent=self)
                return []

        def progress_cb(msg: str) -> None:
            if self.winfo_exists():
                self.after(0, lambda m=msg: self.status_var.set(m) if self.winfo_exists() else None)

        def worker() -> None:
            try:
                recs = fetch_ncbi_subject_records(
                    selected,
                    program=program,
                    prefs=self.preferences,
                    requester=requester,
                    progress_cb=progress_cb,
                )
                if self.winfo_exists():
                    self.after(0, lambda r=recs: _deliver(r))
            except Exception as exc:
                if self.winfo_exists():
                    def _on_err(msg=str(exc)) -> None:
                        self._subject_fetching = False
                        self.status_var.set(f"Subject retrieval failed: {msg}")
                        messagebox.showerror("NCBI Retrieval Failed", msg, parent=self)
                    self.after(0, _on_err)

        threading.Thread(target=worker, daemon=True).start()
        return []

    def annotate_query_with_selected_hits(self) -> int:
        """Annotate the query sequence with the aligned positions of the selected BLAST hit(s)."""
        if self.on_apply_annotations is None:
            return 0
        selected = self._selected_blast_hsps()
        if not selected:
            messagebox.showinfo(
                "No Hit Selected",
                "Select one or more BLAST result rows to annotate the query sequence.",
                parent=self,
            )
            return 0

        ann_map: dict[str, list[SequenceAnnotation]] = {}
        fallback_name = ""
        if self.spec.records:
            idx = max(0, min(len(self.spec.records) - 1, self.spec.target_record_index))
            fallback_name = self.spec.records[idx].name

        for color_idx, hsp in enumerate(selected):
            q_name = hsp.query_name or fallback_name or "Query"
            s_1 = max(1, hsp.query_start)
            e_1 = max(s_1, hsp.query_end)
            short_title = (hsp.hit_accession or hsp.hit_def.split()[0] if hsp.hit_def else "Hit").strip()
            color = ANNOTATION_COLOR_PALETTE[color_idx % len(ANNOTATION_COLOR_PALETTE)]
            note_txt = (
                f"Subject: {hsp.hit_def} ({hsp.h_from}..{hsp.h_to}) | "
                f"Identity: {hsp.pct_identity:.1f}% ({hsp.identity}/{hsp.align_len}) | "
                f"E-value: {hsp.evalue:.2e} | Bit-score: {hsp.bit_score:.1f}"
            )
            ann_map.setdefault(q_name, []).append(
                SequenceAnnotation(
                    label=short_title[:12],
                    name=short_title,
                    start=s_1,
                    end=e_1,
                    category="BLAST Hit",
                    color=color,
                    notes=note_txt,
                    strand=hsp.strand,
                    segments=[(s_1, e_1)],
                )
            )

        self.on_apply_annotations(ann_map)
        total = sum(len(v) for v in ann_map.values())
        self.status_var.set(
            f"Annotated query with {total} selected BLAST hit position(s)."
        )
        return total
