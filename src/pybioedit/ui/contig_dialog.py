"""Interactive OLC Contig Assembly dialog for alignment, Sanger, and ONT reads."""

from __future__ import annotations

import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from typing import TYPE_CHECKING

from ..io import read_sequence_file
from ..models import (
    AssembledContig,
    ContigAssemblyConfig,
    ContigAssemblyResult,
    SequenceRecord,
)
from ..tools import assemble_contigs
from .toolbar_icons import CompactToolbarManager

if TYPE_CHECKING:
    from .main_window import PyBioEditWindow


class ContigAssemblyDialog(tk.Toplevel):
    """Assemble sequences from alignment, Sanger/ONT/FASTA/FASTQ files, or pasted reads."""

    def __init__(
        self,
        parent: PyBioEditWindow,
        initial_records: list[SequenceRecord] | None = None,
    ):
        super().__init__(parent)
        self.app = parent
        self.title("PyBioEdit — Contig Assembly (Overlap–Layout–Consensus)")
        self.geometry("980x640")
        self.minsize(780, 500)

        self.input_records: list[SequenceRecord] = [
            r.clone() for r in (initial_records if initial_records is not None else parent.records)
        ]
        self.assembly_result: ContigAssemblyResult | None = None

        self.min_overlap_var = tk.StringVar(value="20")
        self.min_identity_var = tk.StringVar(value="0.85")
        self.consensus_thresh_var = tk.StringVar(value="0.60")
        self.allow_rc_var = tk.BooleanVar(value=True)
        self.include_consensus_var = tk.BooleanVar(value=True)

        self._build_ui()
        self._refresh_input_list()
        if len(self.input_records) >= 2:
            self.run_assembly()

    def _build_ui(self) -> None:
        self.toolbar_mgr = CompactToolbarManager(self)

        self.toolbar_mgr.add_action("Load Reads (FASTA/FASTQ)", self._load_reads_file, tabler_icon="file-open")
        self.toolbar_mgr.add_action("Paste Reads", self._open_paste_reads_dialog, tabler_icon="clipboard")
        self.toolbar_mgr.add_action("Import from Alignment", self._import_from_alignment, tabler_icon="dna")
        self.toolbar_mgr.add_action("Clear Inputs", self._clear_inputs, tabler_icon="trash")
        self.toolbar_mgr.add_separator()
        self.toolbar_mgr.add_action("Assemble Contigs", self.run_assembly, tabler_icon="git-merge")
        self.toolbar_mgr.add_separator()

        cfg_f = ttk.Frame(self.toolbar_mgr._left_bar)
        ttk.Label(cfg_f, text="Ov:").pack(side=tk.LEFT)
        ttk.Entry(cfg_f, textvariable=self.min_overlap_var, width=4).pack(side=tk.LEFT, padx=(1, 4))
        ttk.Label(cfg_f, text="ID:").pack(side=tk.LEFT)
        ttk.Entry(cfg_f, textvariable=self.min_identity_var, width=4).pack(side=tk.LEFT, padx=(1, 4))
        ttk.Label(cfg_f, text="Cons:").pack(side=tk.LEFT)
        ttk.Entry(cfg_f, textvariable=self.consensus_thresh_var, width=4).pack(side=tk.LEFT, padx=(1, 2))
        self.toolbar_mgr.add_widget(cfg_f, "Assembly Parameters", min_width_px=195)
        self.toolbar_mgr.add_checkbutton("Allow Reverse Complement", self.allow_rc_var, short_label="RC", min_width_px=42)
        self.toolbar_mgr.add_checkbutton("Include Consensus", self.include_consensus_var, short_label="+Cons", min_width_px=58)

        split = ttk.PanedWindow(self, orient=tk.HORIZONTAL)
        split.pack(side=tk.TOP, fill=tk.BOTH, expand=True, padx=8, pady=(0, 6))

        # Left pane: Input reads
        left_f = ttk.LabelFrame(split, text="Input Sequences / Reads", padding=6)
        split.add(left_f, weight=1)
        self.input_tree = ttk.Treeview(
            left_f, columns=("name", "length"), show="headings", selectmode="extended", height=16
        )
        self.input_tree.heading("name", text="Sequence Name")
        self.input_tree.heading("length", text="Length")
        self.input_tree.column("name", width=180, anchor=tk.W)
        self.input_tree.column("length", width=70, anchor=tk.E)
        self.input_tree.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        # Right pane: Assembled contigs + alignment/consensus preview
        right_f = ttk.LabelFrame(split, text="Assembled Contigs & Alignment", padding=6)
        split.add(right_f, weight=3)

        self.contig_tree = ttk.Treeview(
            right_f,
            columns=("contig", "reads", "len", "consensus"),
            show="headings",
            selectmode="browse",
            height=6,
        )
        self.contig_tree.heading("contig", text="Contig")
        self.contig_tree.heading("reads", text="Reads")
        self.contig_tree.heading("len", text="Length")
        self.contig_tree.heading("consensus", text="Consensus Preview")
        self.contig_tree.column("contig", width=105, anchor=tk.W)
        self.contig_tree.column("reads", width=60, anchor=tk.CENTER)
        self.contig_tree.column("len", width=65, anchor=tk.CENTER)
        self.contig_tree.column("consensus", width=340, anchor=tk.W)
        self.contig_tree.pack(side=tk.TOP, fill=tk.X, pady=(0, 6))
        self.contig_tree.bind("<<TreeviewSelect>>", lambda _e: self._refresh_contig_alignment_view())

        aln_box_f = ttk.Frame(right_f)
        aln_box_f.pack(side=tk.TOP, fill=tk.BOTH, expand=True)
        self.aln_text = tk.Text(
            aln_box_f, font=("Courier New", 9), bg="#f8f9fa", wrap=tk.NONE
        )
        self.aln_hbar = ttk.Scrollbar(aln_box_f, orient=tk.HORIZONTAL, command=self.aln_text.xview)
        self.aln_vbar = ttk.Scrollbar(aln_box_f, orient=tk.VERTICAL, command=self.aln_text.yview)
        self.aln_text.configure(xscrollcommand=self.aln_hbar.set, yscrollcommand=self.aln_vbar.set)
        self.aln_text.grid(row=0, column=0, sticky="nsew")
        self.aln_vbar.grid(row=0, column=1, sticky="ns")
        self.aln_hbar.grid(row=1, column=0, sticky="ew")
        aln_box_f.rowconfigure(0, weight=1)
        aln_box_f.columnconfigure(0, weight=1)

        # Bottom action bar
        bot = ttk.Frame(self, padding=(8, 4))
        bot.pack(side=tk.BOTTOM, fill=tk.X)
        ttk.Button(
            bot, text="Send Contig to New Alignment", command=self.send_selected_contig_to_new_alignment
        ).pack(side=tk.LEFT, padx=(0, 8))
        ttk.Button(
            bot, text="Send All Contigs to New Alignment", command=self.send_all_contigs_to_new_alignment
        ).pack(side=tk.LEFT, padx=(0, 8))

        self.status_var = tk.StringVar(value="Ready")
        ttk.Label(
            self, textvariable=self.status_var, relief=tk.SUNKEN, anchor=tk.W, padding=(8, 3)
        ).pack(side=tk.BOTTOM, fill=tk.X)

    def _refresh_input_list(self) -> None:
        for item in self.input_tree.get_children():
            self.input_tree.delete(item)
        for idx, rec in enumerate(self.input_records):
            ug_len = len("".join(c for c in rec.sequence_str if c not in ("-", ".", " ")))
            self.input_tree.insert("", tk.END, iid=str(idx), values=(rec.name, ug_len))

    def _load_reads_file(self) -> None:
        path = filedialog.askopenfilename(
            title="Load Reads for Contig Assembly",
            filetypes=[
                ("Sequence / Read Files", "*.fasta *.fa *.fna *.fastq *.fq *.gb *.gbk *.dna"),
                ("All Files", "*.*"),
            ],
            parent=self,
        )
        if not path:
            return
        try:
            loaded = read_sequence_file(path)
            self.input_records.extend(loaded)
            self._refresh_input_list()
            self.status_var.set(f"Loaded {len(loaded)} read(s) from {path}.")
        except Exception as exc:
            messagebox.showerror("Load Error", str(exc), parent=self)

    def _import_from_alignment(self) -> None:
        if not self.app.records:
            return
        self.input_records = [r.clone() for r in self.app.records]
        self._refresh_input_list()
        self.status_var.set(f"Imported {len(self.input_records)} sequence(s) from main alignment.")

    def _clear_inputs(self) -> None:
        self.input_records.clear()
        self.assembly_result = None
        self._refresh_input_list()
        for item in self.contig_tree.get_children():
            self.contig_tree.delete(item)
        self.aln_text.configure(state=tk.NORMAL)
        self.aln_text.delete("1.0", tk.END)
        self.aln_text.configure(state=tk.DISABLED)

    def _open_paste_reads_dialog(self) -> None:
        dlg = tk.Toplevel(self)
        dlg.title("Paste FASTA or Raw Reads")
        dlg.geometry("520x320")
        dlg.transient(self)

        txt = tk.Text(dlg, font=("Courier New", 9), wrap=tk.NONE)
        txt.pack(side=tk.TOP, fill=tk.BOTH, expand=True, padx=8, pady=8)
        txt.insert("1.0", ">Read_A\n\n>Read_B\n")

        def _add() -> None:
            raw = txt.get("1.0", tk.END).strip()
            if not raw:
                dlg.destroy()
                return
            added = 0
            cur_name: str | None = None
            cur_seq: list[str] = []
            for line in raw.splitlines():
                ln = line.strip()
                if not ln:
                    continue
                if ln.startswith(">"):
                    if cur_name and cur_seq:
                        self.input_records.append(SequenceRecord.from_str(cur_name, "".join(cur_seq)))
                        added += 1
                    cur_name = ln[1:].strip() or f"Read_{added + 1}"
                    cur_seq = []
                else:
                    cur_seq.append(ln)
            if cur_name and cur_seq:
                self.input_records.append(SequenceRecord.from_str(cur_name, "".join(cur_seq)))
                added += 1
            if added == 0:
                self.input_records.append(
                    SequenceRecord.from_str(f"Read_{len(self.input_records) + 1}", raw)
                )
            self._refresh_input_list()
            dlg.destroy()

        ttk.Button(dlg, text="Add Reads", command=_add).pack(side=tk.RIGHT, padx=8, pady=(0, 8))

    def _build_config(self) -> ContigAssemblyConfig:
        try:
            min_ov = max(4, int(float(self.min_overlap_var.get().strip() or "20")))
        except ValueError:
            min_ov = 20
        try:
            min_id = max(0.1, min(1.0, float(self.min_identity_var.get().strip() or "0.85")))
        except ValueError:
            min_id = 0.85
        try:
            cons_th = max(0.5, min(1.0, float(self.consensus_thresh_var.get().strip() or "0.60")))
        except ValueError:
            cons_th = 0.60
        return ContigAssemblyConfig(
            min_overlap=min_ov,
            min_identity=min_id,
            allow_reverse_complement=bool(self.allow_rc_var.get()),
            consensus_threshold=cons_th,
            include_consensus_in_alignment=bool(self.include_consensus_var.get()),
        )

    def run_assembly(self) -> ContigAssemblyResult:
        cfg = self._build_config()
        res = assemble_contigs(self.input_records, cfg)
        self.assembly_result = res

        for item in self.contig_tree.get_children():
            self.contig_tree.delete(item)

        for idx, ctg in enumerate(res.contigs):
            cons_str = ctg.consensus_record.sequence_str if ctg.consensus_record else ""
            preview = cons_str[:48] + ("…" if len(cons_str) > 48 else "")
            self.contig_tree.insert(
                "",
                tk.END,
                iid=str(idx),
                values=(ctg.contig_id, ctg.num_reads, ctg.length, preview),
            )

        if res.contigs:
            self.contig_tree.selection_set("0")
            self.contig_tree.focus("0")
            self._refresh_contig_alignment_view()
        else:
            self.aln_text.configure(state=tk.NORMAL)
            self.aln_text.delete("1.0", tk.END)
            self.aln_text.insert("1.0", "No overlapping contigs formed with current thresholds.")
            self.aln_text.configure(state=tk.DISABLED)

        self.status_var.set(
            f"Assembled {len(res.contigs)} contig(s) from {len(self.input_records)} input(s) "
            f"({len(res.singleton_records)} singleton(s))."
        )
        return res

    def _selected_contig(self) -> AssembledContig | None:
        if not self.assembly_result or not self.assembly_result.contigs:
            return None
        sel = self.contig_tree.selection()
        idx = int(sel[0]) if sel else 0
        if 0 <= idx < len(self.assembly_result.contigs):
            return self.assembly_result.contigs[idx]
        return None

    def _refresh_contig_alignment_view(self) -> None:
        ctg = self._selected_contig()
        self.aln_text.configure(state=tk.NORMAL)
        self.aln_text.delete("1.0", tk.END)
        if ctg is None:
            self.aln_text.configure(state=tk.DISABLED)
            return

        recs = ctg.to_alignment_records(include_consensus=bool(self.include_consensus_var.get()))
        max_name_w = max((len(r.name) for r in recs), default=10)
        lines: list[str] = []
        for r in recs:
            lines.append(f"{r.name:<{max_name_w}}  {r.sequence_str}")
        self.aln_text.insert("1.0", "\n".join(lines) + "\n")
        self.aln_text.configure(state=tk.DISABLED)

    def _open_records_in_new_alignment(self, recs: list[SequenceRecord], label: str) -> PyBioEditWindow | None:
        if not recs:
            return None
        cloned = [r.clone() for r in recs]
        session = getattr(self.app, "session", None)
        if session is not None and hasattr(session, "new_window"):
            new_win = session.new_window(records=cloned, current_file=None, load_demo=False)
            new_win.seq_type_var.set("DNA")
            new_win.redraw()
            new_win.status_var.set(f"Loaded {label} ({len(cloned)} sequence(s)).")
            self.status_var.set(f"Opened {label} ({len(cloned)} sequence(s)) in a new alignment window.")
            return new_win
        self.app._push_undo()
        self.app.records.extend(cloned)
        self.app.seq_type_var.set("DNA")
        self.app.redraw()
        return self.app

    def send_selected_contig_to_new_alignment(self) -> PyBioEditWindow | None:
        ctg = self._selected_contig()
        if ctg is None:
            messagebox.showinfo("No Contig", "Assemble or select a contig first.", parent=self)
            return None
        recs = ctg.to_alignment_records(include_consensus=bool(self.include_consensus_var.get()))
        return self._open_records_in_new_alignment(recs, ctg.contig_id)

    def send_all_contigs_to_new_alignment(self) -> list[PyBioEditWindow]:
        if not self.assembly_result or not self.assembly_result.contigs:
            messagebox.showinfo("No Contigs", "No assembled contigs available.", parent=self)
            return []
        inc_cons = bool(self.include_consensus_var.get())
        opened: list[PyBioEditWindow] = []
        for ctg in self.assembly_result.contigs:
            recs = ctg.to_alignment_records(include_consensus=inc_cons)
            win = self._open_records_in_new_alignment(recs, ctg.contig_id)
            if win is not None:
                opened.append(win)
        return opened

    def send_selected_contig_to_alignment(self) -> PyBioEditWindow | None:
        return self.send_selected_contig_to_new_alignment()

    def send_all_contigs_to_alignment(self) -> list[PyBioEditWindow]:
        return self.send_all_contigs_to_new_alignment()
