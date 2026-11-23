"""Five-tab Primer3Plus parameter window (Main, General, Advanced, Internal Oligo, Penalties)."""

from __future__ import annotations

import tkinter as tk
from tkinter import messagebox, ttk
from typing import Any

from ..models import SequenceRecord
from ..tools.base import ToolJobSpec
from ..tools.primer3_config import Primer3Config
from .primer3_main_tab import Primer3MainTab


class _ScrollableTab(ttk.Frame):
    """Scrollable container for dense Primer3 / Primer3Plus parameter forms."""

    def __init__(self, parent: tk.Misc):
        super().__init__(parent)
        self.canvas = tk.Canvas(self, highlightthickness=0)
        self.vbar = ttk.Scrollbar(self, orient=tk.VERTICAL, command=self.canvas.yview)
        self.canvas.configure(yscrollcommand=self.vbar.set)
        self.canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.vbar.pack(side=tk.RIGHT, fill=tk.Y)

        self.inner = ttk.Frame(self.canvas, padding=12)
        self._win_id = self.canvas.create_window((0, 0), window=self.inner, anchor=tk.NW)
        self.inner.bind("<Configure>", self._on_inner_cfg)
        self.canvas.bind("<Configure>", self._on_canvas_cfg)

    def _on_inner_cfg(self, _e=None) -> None:
        self.canvas.configure(scrollregion=self.canvas.bbox("all"))

    def _on_canvas_cfg(self, e) -> None:
        self.canvas.itemconfigure(self._win_id, width=max(200, e.width - 4))


class Primer3OptionsDialog(tk.Toplevel):
    """Modal five-tab Primer3Plus options dialog producing a ToolJobSpec."""

    def __init__(
        self,
        parent: tk.Misc,
        records: list[SequenceRecord],
        default_row: int = 0,
        initial_cfg: Primer3Config | None = None,
    ):
        super().__init__(parent)
        self.records = records
        self.default_row = max(0, min(len(records) - 1, default_row)) if records else 0
        self.base_cfg = initial_cfg.clone() if initial_cfg is not None else Primer3Config()
        self.result_spec: ToolJobSpec | None = None

        rec_name = records[self.default_row].name if records else "Sequence"
        self.title(f"PyBioEdit — Primer3 Parameters: {rec_name}")
        self.geometry("980x690")
        self.minsize(820, 540)
        self.transient(parent)
        self.grab_set()

        self._field_vars: dict[str, tuple[tk.Variable, type]] = {}

        outer = ttk.Frame(self, padding=8)
        outer.pack(fill=tk.BOTH, expand=True)

        # Top sequence selector if multiple sequences are open
        if len(records) > 1:
            top_bar = ttk.Frame(outer, padding=(0, 0, 0, 6))
            top_bar.pack(side=tk.TOP, fill=tk.X)
            ttk.Label(top_bar, text="Template Sequence:").pack(side=tk.LEFT, padx=(0, 6))
            self._seq_labels = [f"{i + 1}: {r.name}" for i, r in enumerate(records)]
            self._seq_var = tk.StringVar(value=self._seq_labels[self.default_row])
            cb = ttk.Combobox(
                top_bar,
                textvariable=self._seq_var,
                values=self._seq_labels,
                width=36,
                state="readonly",
            )
            cb.pack(side=tk.LEFT)
            cb.bind("<<ComboboxSelected>>", self._on_sequence_changed)
        else:
            self._seq_var = None

        self.notebook = ttk.Notebook(outer)
        self.notebook.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        active_rec = records[self.default_row]
        self.main_tab = Primer3MainTab(self.notebook, active_rec, self.base_cfg)
        self.notebook.add(self.main_tab, text="Main")

        self._build_general_tab()
        self._build_advanced_tab()
        self._build_internal_oligo_tab()
        self._build_penalties_tab()

        footer = ttk.Frame(outer, padding=(0, 8, 0, 0))
        footer.pack(side=tk.BOTTOM, fill=tk.X)

        ttk.Button(
            footer, text="Reset Defaults", width=15, command=self._reset_defaults
        ).pack(side=tk.LEFT)
        ttk.Button(footer, text="Cancel", width=10, command=self.destroy).pack(
            side=tk.RIGHT, padx=(6, 0)
        )
        ttk.Button(footer, text="Run Primer3", width=14, command=self._on_run).pack(
            side=tk.RIGHT
        )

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

    def _selected_record_index(self) -> int:
        if self._seq_var is None:
            return self.default_row
        val = self._seq_var.get()
        if ":" in val:
            p = val.split(":", 1)[0].strip()
            if p.isdigit():
                return max(0, min(len(self.records) - 1, int(p) - 1))
        return self.default_row

    def _on_sequence_changed(self, _event=None) -> None:
        idx = self._selected_record_index()
        cur_cfg = self._collect_config()
        self.main_tab.destroy()
        self.main_tab = Primer3MainTab(self.notebook, self.records[idx], cur_cfg)
        self.notebook.insert(0, self.main_tab, text="Main")
        self.notebook.select(0)

    def _add_param_row(
        self,
        parent: ttk.Frame,
        row_idx: int,
        label: str,
        attr_name: str,
        value: Any,
        cast_type: type,
        width: int = 16,
    ) -> None:
        ttk.Label(parent, text=label).grid(
            row=row_idx, column=0, sticky=tk.W, pady=3, padx=(0, 12)
        )
        if cast_type is bool:
            var: tk.Variable = tk.BooleanVar(value=bool(int(value) if isinstance(value, (int, str)) and str(value).isdigit() else value))
            ttk.Checkbutton(parent, variable=var).grid(row=row_idx, column=1, sticky=tk.W, pady=3)
        else:
            var = tk.StringVar(value=str(value))
            ttk.Entry(parent, textvariable=var, width=width).grid(
                row=row_idx, column=1, sticky=tk.W, pady=3
            )
        self._field_vars[attr_name] = (var, cast_type)

    def _build_general_tab(self) -> None:
        st = _ScrollableTab(self.notebook)
        self.notebook.add(st, text="General Settings")
        f = st.inner
        c = self.base_cfg

        rows = [
            ("Product Size Ranges (e.g. 100-300 301-600)", "product_size_ranges", c.product_size_ranges, str, 28),
            ("Primer Size Min (nt)", "primer_min_size", c.primer_min_size, int, 10),
            ("Primer Size Opt (nt)", "primer_opt_size", c.primer_opt_size, int, 10),
            ("Primer Size Max (nt)", "primer_max_size", c.primer_max_size, int, 10),
            ("Primer Tm Min (C)", "primer_min_tm", c.primer_min_tm, float, 10),
            ("Primer Tm Opt (C)", "primer_opt_tm", c.primer_opt_tm, float, 10),
            ("Primer Tm Max (C)", "primer_max_tm", c.primer_max_tm, float, 10),
            ("Max Tm Difference (C)", "primer_max_tm_diff", c.primer_max_tm_diff, float, 10),
            ("Primer GC% Min", "primer_min_gc", c.primer_min_gc, float, 10),
            ("Primer GC% Max", "primer_max_gc", c.primer_max_gc, float, 10),
            ("Max 3' Stability (kcal/mol)", "primer_max_end_stability", c.primer_max_end_stability, float, 10),
            ("Max Poly-X Run", "primer_max_poly_x", c.primer_max_poly_x, int, 10),
            ("GC Clamp", "primer_gc_clamp", c.primer_gc_clamp, int, 10),
            ("Number of Primer Pairs to Return", "primer_num_return", c.primer_num_return, int, 10),
            ("Monovalent Cations (mM)", "primer_salt_monovalent", c.primer_salt_monovalent, float, 10),
            ("Divalent Cations (mM)", "primer_salt_divalent", c.primer_salt_divalent, float, 10),
            ("dNTP Concentration (mM)", "primer_dntp_conc", c.primer_dntp_conc, float, 10),
            ("DNA Concentration (nM)", "primer_dna_conc", c.primer_dna_conc, float, 10),
            ("Tm Formula (0=Breslauer, 1=SantaLucia)", "primer_tm_formula", c.primer_tm_formula, int, 10),
            ("Salt Correction Formula (0..2)", "primer_salt_corrections", c.primer_salt_corrections, int, 10),
            ("Thermodynamic Oligo Alignment", "primer_thermodynamic_oligo_alignment", c.primer_thermodynamic_oligo_alignment, int, 10),
            ("Thermodynamic Template Alignment", "primer_thermodynamic_template_alignment", c.primer_thermodynamic_template_alignment, int, 10),
        ]
        for idx, (lbl, attr, val, tp, w) in enumerate(rows):
            self._add_param_row(f, idx, lbl, attr, val, tp, width=w)

    def _build_advanced_tab(self) -> None:
        st = _ScrollableTab(self.notebook)
        self.notebook.add(st, text="Advanced Settings")
        f = st.inner
        c = self.base_cfg

        rows = [
            ("Max Ns Accepted in Primer", "primer_max_ns_accepted", c.primer_max_ns_accepted, int, 10),
            ("Liberal Base (1=Yes, 0=No)", "primer_liberal_base", c.primer_liberal_base, int, 10),
            ("First Base Index", "primer_first_base_index", c.primer_first_base_index, int, 10),
            ("Min 3' Distance from Left Target", "primer_min_left_three_prime_distance", c.primer_min_left_three_prime_distance, int, 10),
            ("Min 3' Distance from Right Target", "primer_min_right_three_prime_distance", c.primer_min_right_three_prime_distance, int, 10),
            ("Max Self Complementarity (Any)", "primer_max_self_any", c.primer_max_self_any, float, 10),
            ("Max Self Complementarity (3' End)", "primer_max_self_end", c.primer_max_self_end, float, 10),
            ("Max Pair Complementarity (Any)", "primer_pair_max_compl_any", c.primer_pair_max_compl_any, float, 10),
            ("Max Pair Complementarity (3' End)", "primer_pair_max_compl_end", c.primer_pair_max_compl_end, float, 10),
            ("Max Hairpin (kcal/mol or score)", "primer_max_hairpin", c.primer_max_hairpin, float, 10),
            ("Max Template Mispriming", "primer_max_template_mispriming", c.primer_max_template_mispriming, float, 10),
            ("Max Pair Template Mispriming", "primer_pair_max_template_mispriming", c.primer_pair_max_template_mispriming, float, 10),
            ("Library Ambiguity Codes Consensus", "primer_lib_ambiguity_codes_consensus", c.primer_lib_ambiguity_codes_consensus, int, 10),
            ("Lowercase Masking", "primer_lowercase_masking", c.primer_lowercase_masking, int, 10),
            ("Pick Anyway (Ignore Constraints)", "primer_pick_anyway", c.primer_pick_anyway, int, 10),
            ("Explain Flag", "primer_explain_flag", c.primer_explain_flag, int, 10),
        ]
        for idx, (lbl, attr, val, tp, w) in enumerate(rows):
            self._add_param_row(f, idx, lbl, attr, val, tp, width=w)

    def _build_internal_oligo_tab(self) -> None:
        st = _ScrollableTab(self.notebook)
        self.notebook.add(st, text="Internal Oligo")
        f = st.inner
        c = self.base_cfg

        rows = [
            ("Internal Oligo Min Size (nt)", "primer_internal_min_size", c.primer_internal_min_size, int, 10),
            ("Internal Oligo Opt Size (nt)", "primer_internal_opt_size", c.primer_internal_opt_size, int, 10),
            ("Internal Oligo Max Size (nt)", "primer_internal_max_size", c.primer_internal_max_size, int, 10),
            ("Internal Oligo Min Tm (C)", "primer_internal_min_tm", c.primer_internal_min_tm, float, 10),
            ("Internal Oligo Opt Tm (C)", "primer_internal_opt_tm", c.primer_internal_opt_tm, float, 10),
            ("Internal Oligo Max Tm (C)", "primer_internal_max_tm", c.primer_internal_max_tm, float, 10),
            ("Internal Oligo Min GC%", "primer_internal_min_gc", c.primer_internal_min_gc, float, 10),
            ("Internal Oligo Max GC%", "primer_internal_max_gc", c.primer_internal_max_gc, float, 10),
            ("Internal Oligo Max Poly-X", "primer_internal_max_poly_x", c.primer_internal_max_poly_x, int, 10),
            ("Internal Oligo Max Ns", "primer_internal_max_ns_accepted", c.primer_internal_max_ns_accepted, int, 10),
            ("Internal Oligo Max Self Any", "primer_internal_max_self_any", c.primer_internal_max_self_any, float, 10),
            ("Internal Oligo Max Self End", "primer_internal_max_self_end", c.primer_internal_max_self_end, float, 10),
            ("Internal Oligo Max Hairpin", "primer_internal_max_hairpin", c.primer_internal_max_hairpin, float, 10),
            ("Internal Oligo Monovalent Salt (mM)", "primer_internal_salt_monovalent", c.primer_internal_salt_monovalent, float, 10),
            ("Internal Oligo DNA Conc (nM)", "primer_internal_dna_conc", c.primer_internal_dna_conc, float, 10),
        ]
        for idx, (lbl, attr, val, tp, w) in enumerate(rows):
            self._add_param_row(f, idx, lbl, attr, val, tp, width=w)

    def _build_penalties_tab(self) -> None:
        st = _ScrollableTab(self.notebook)
        self.notebook.add(st, text="Penalties")
        f = st.inner
        c = self.base_cfg

        rows = [
            ("Weight Tm < Opt", "primer_wt_tm_lt", c.primer_wt_tm_lt, float, 10),
            ("Weight Tm > Opt", "primer_wt_tm_gt", c.primer_wt_tm_gt, float, 10),
            ("Weight Size < Opt", "primer_wt_size_lt", c.primer_wt_size_lt, float, 10),
            ("Weight Size > Opt", "primer_wt_size_gt", c.primer_wt_size_gt, float, 10),
            ("Weight GC% < Min", "primer_wt_gc_percent_lt", c.primer_wt_gc_percent_lt, float, 10),
            ("Weight GC% > Max", "primer_wt_gc_percent_gt", c.primer_wt_gc_percent_gt, float, 10),
            ("Weight Self Any", "primer_wt_self_any", c.primer_wt_self_any, float, 10),
            ("Weight Self End", "primer_wt_self_end", c.primer_wt_self_end, float, 10),
            ("Weight Hairpin", "primer_wt_hairpin", c.primer_wt_hairpin, float, 10),
            ("Weight Num Ns", "primer_wt_num_ns", c.primer_wt_num_ns, float, 10),
            ("Weight 3' End Stability", "primer_wt_end_stability", c.primer_wt_end_stability, float, 10),
            ("Pair Weight Product Size < Opt", "primer_pair_wt_product_size_lt", c.primer_pair_wt_product_size_lt, float, 10),
            ("Pair Weight Product Size > Opt", "primer_pair_wt_product_size_gt", c.primer_pair_wt_product_size_gt, float, 10),
            ("Pair Weight Compl Any", "primer_pair_wt_compl_any", c.primer_pair_wt_compl_any, float, 10),
            ("Pair Weight Compl End", "primer_pair_wt_compl_end", c.primer_pair_wt_compl_end, float, 10),
            ("Pair Weight Template Mispriming", "primer_pair_wt_template_mispriming", c.primer_pair_wt_template_mispriming, float, 10),
            ("Internal Weight Tm < Opt", "primer_internal_wt_tm_lt", c.primer_internal_wt_tm_lt, float, 10),
            ("Internal Weight Tm > Opt", "primer_internal_wt_tm_gt", c.primer_internal_wt_tm_gt, float, 10),
            ("Internal Weight Size < Opt", "primer_internal_wt_size_lt", c.primer_internal_wt_size_lt, float, 10),
            ("Internal Weight Size > Opt", "primer_internal_wt_size_gt", c.primer_internal_wt_size_gt, float, 10),
            ("Internal Weight GC% < Min", "primer_internal_wt_gc_percent_lt", c.primer_internal_wt_gc_percent_lt, float, 10),
            ("Internal Weight GC% > Max", "primer_internal_wt_gc_percent_gt", c.primer_internal_wt_gc_percent_gt, float, 10),
            ("Internal Weight Self Any", "primer_internal_wt_self_any", c.primer_internal_wt_self_any, float, 10),
            ("Internal Weight Self End", "primer_internal_wt_self_end", c.primer_internal_wt_self_end, float, 10),
            ("Internal Weight Hairpin", "primer_internal_wt_hairpin", c.primer_internal_wt_hairpin, float, 10),
        ]
        for idx, (lbl, attr, val, tp, w) in enumerate(rows):
            self._add_param_row(f, idx, lbl, attr, val, tp, width=w)

    def _reset_defaults(self) -> None:
        fresh = Primer3Config()
        for attr, (var, tp) in self._field_vars.items():
            if hasattr(fresh, attr):
                val = getattr(fresh, attr)
                if isinstance(var, tk.BooleanVar):
                    var.set(bool(val))
                else:
                    var.set(str(val))
        self.main_tab.pick_left_var.set(fresh.pick_left)
        self.main_tab.left_primer_var.set(fresh.left_primer_seq)
        self.main_tab.left_overhang_var.set(fresh.left_5prime_overhang)
        self.main_tab.pick_right_var.set(fresh.pick_right)
        self.main_tab.right_primer_var.set(fresh.right_primer_seq)
        self.main_tab.right_overhang_var.set(fresh.right_5prime_overhang)
        self.main_tab.pick_probe_var.set(fresh.pick_internal_oligo)
        self.main_tab.probe_seq_var.set(fresh.internal_oligo_seq)

    def _collect_config(self) -> Primer3Config:
        cfg = self.base_cfg.clone()
        self.main_tab.apply_to_config(cfg)
        for attr, (var, tp) in self._field_vars.items():
            if isinstance(var, tk.BooleanVar):
                setattr(cfg, attr, 1 if var.get() else 0)
            else:
                raw_s = str(var.get()).strip()
                if tp is int:
                    setattr(cfg, attr, int(raw_s))
                elif tp is float:
                    setattr(cfg, attr, float(raw_s))
                else:
                    setattr(cfg, attr, raw_s)
        return cfg

    def _on_run(self) -> None:
        try:
            cfg = self._collect_config()
        except ValueError as exc:
            messagebox.showwarning("Invalid Parameter", f"Please check Primer3 parameter values: {exc}", parent=self)
            return

        self.result_spec = ToolJobSpec(
            tool_id="primer3_core",
            records=[r.clone() for r in self.records],
            params={"primer3_config": cfg},
            target_record_index=self._selected_record_index(),
        )
        self.destroy()
