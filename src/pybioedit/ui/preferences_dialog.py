"""Tabbed modal Preferences dialog for Appearance, Color Schemes, External Tools, and Shortcuts."""

from __future__ import annotations

import tkinter as tk
from tkinter import colorchooser, filedialog, messagebox, ttk
from typing import Callable

from ..aligners import find_aligner_executable
from ..config.keybindings import (
    ACTION_LABELS,
    DEFAULT_KEYBINDINGS,
    detect_shortcut_conflicts,
    validate_tk_shortcut,
)
from ..config.preferences import (
    EXTERNAL_TOOL_KEYS,
    UserPreferences,
    get_preferences_path,
    save_preferences,
)
from ..config.themes import (
    AA_COLOR_SCHEMES,
    DEFAULT_FEATURE_COLORS,
    NUC_COLOR_SCHEMES,
    UI_THEMES,
)


class PreferencesDialog(tk.Toplevel):
    """Modal configuration dialog saving UserPreferences and notifying active windows."""

    def __init__(
        self,
        parent: tk.Misc,
        preferences: UserPreferences,
        on_apply: Callable[[UserPreferences], None] | None = None,
    ):
        super().__init__(parent)
        self.title("PyBioEdit — Preferences")
        self.geometry("820x640")
        self.minsize(720, 560)
        self.transient(parent)
        self.grab_set()

        self._working = preferences.clone()
        self._on_apply = on_apply

        outer = ttk.Frame(self, padding=10)
        outer.pack(fill=tk.BOTH, expand=True)

        footer = ttk.Frame(outer, padding=(0, 8, 0, 0))
        footer.pack(fill=tk.X, side=tk.BOTTOM)

        self.notebook = ttk.Notebook(outer)
        self.notebook.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self._build_appearance_tab()
        self._build_colors_tab()
        self._build_tools_tab()
        self._build_shortcuts_tab()

        ttk.Label(
            footer,
            text=f"Config file: {get_preferences_path()}",
            font=("TkDefaultFont", 8),
        ).pack(side=tk.LEFT)

        ttk.Button(footer, text="Cancel", width=10, command=self.destroy).pack(
            side=tk.RIGHT, padx=(6, 0)
        )
        ttk.Button(footer, text="Save & Apply", width=14, command=self._on_save).pack(
            side=tk.RIGHT
        )
        ttk.Button(footer, text="Reset All Defaults", width=16, command=self._on_reset_all).pack(
            side=tk.RIGHT, padx=(0, 12)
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

    def _build_appearance_tab(self) -> None:
        tab = ttk.Frame(self.notebook, padding=14)
        self.notebook.add(tab, text="Appearance")

        self.ui_theme_var = tk.StringVar(value=self._working.ui_theme)
        self.font_family_var = tk.StringVar(value=self._working.font_family)
        self.font_size_var = tk.IntVar(value=self._working.font_size)
        self.ui_scale_var = tk.DoubleVar(value=self._working.ui_scale)
        self.auto_hidpi_var = tk.BooleanVar(value=self._working.auto_hidpi)
        self.cell_w_var = tk.IntVar(value=self._working.default_cell_w)
        self.cell_h_var = tk.IntVar(value=self._working.default_cell_h)
        self.shade_mode_var = tk.StringVar(value=self._working.default_shade_mode)
        self.thresh_var = tk.DoubleVar(value=self._working.consensus_threshold)

        row = 0
        ttk.Label(tab, text="UI Theme:").grid(row=row, column=0, sticky=tk.W, pady=6, padx=(0, 12))
        ttk.Combobox(
            tab,
            textvariable=self.ui_theme_var,
            values=list(UI_THEMES.keys()),
            width=22,
            state="readonly",
        ).grid(row=row, column=1, sticky=tk.W, pady=6)

        row += 1
        ttk.Label(tab, text="Alignment Font Family:").grid(
            row=row, column=0, sticky=tk.W, pady=6, padx=(0, 12)
        )
        ttk.Combobox(
            tab,
            textvariable=self.font_family_var,
            values=["Courier New", "Consolas", "DejaVu Sans Mono", "Menlo", "Monaco", "TkFixedFont"],
            width=22,
        ).grid(row=row, column=1, sticky=tk.W, pady=6)

        row += 1
        ttk.Label(tab, text="Base Font Size (pt):").grid(
            row=row, column=0, sticky=tk.W, pady=6, padx=(0, 12)
        )
        ttk.Spinbox(tab, from_=7, to=24, textvariable=self.font_size_var, width=8).grid(
            row=row, column=1, sticky=tk.W, pady=6
        )

        row += 1
        ttk.Label(tab, text="UI Scale:").grid(
            row=row, column=0, sticky=tk.W, pady=6, padx=(0, 12)
        )
        scale_row = ttk.Frame(tab)
        scale_row.grid(row=row, column=1, sticky=tk.W, pady=6)
        ttk.Spinbox(
            scale_row,
            from_=0.75,
            to=3.00,
            increment=0.05,
            textvariable=self.ui_scale_var,
            width=8,
        ).pack(side=tk.LEFT)
        ttk.Checkbutton(
            scale_row,
            text="Auto-detect HiDPI scaling",
            variable=self.auto_hidpi_var,
        ).pack(side=tk.LEFT, padx=(12, 0))

        row += 1
        ttk.Label(tab, text="Default Cell Width (px):").grid(
            row=row, column=0, sticky=tk.W, pady=6, padx=(0, 12)
        )
        ttk.Spinbox(tab, from_=8, to=28, textvariable=self.cell_w_var, width=8).grid(
            row=row, column=1, sticky=tk.W, pady=6
        )

        row += 1
        ttk.Label(tab, text="Default Cell Height (px):").grid(
            row=row, column=0, sticky=tk.W, pady=6, padx=(0, 12)
        )
        ttk.Spinbox(tab, from_=14, to=36, textvariable=self.cell_h_var, width=8).grid(
            row=row, column=1, sticky=tk.W, pady=6
        )

        row += 1
        ttk.Label(tab, text="Default Shading Mode:").grid(
            row=row, column=0, sticky=tk.W, pady=6, padx=(0, 12)
        )
        ttk.Combobox(
            tab,
            textvariable=self.shade_mode_var,
            values=["Color", "Identity", "Dots"],
            width=16,
            state="readonly",
        ).grid(row=row, column=1, sticky=tk.W, pady=6)

        row += 1
        ttk.Label(tab, text="Consensus Identity Threshold:").grid(
            row=row, column=0, sticky=tk.W, pady=6, padx=(0, 12)
        )
        thresh_frame = ttk.Frame(tab)
        thresh_frame.grid(row=row, column=1, sticky=tk.W, pady=6)
        ttk.Scale(
            thresh_frame,
            from_=0.30,
            to=1.00,
            variable=self.thresh_var,
            orient=tk.HORIZONTAL,
            length=180,
            command=lambda _v: self._thresh_lbl.configure(
                text=f"{int(round(self.thresh_var.get() * 100))}%"
            ),
        ).pack(side=tk.LEFT)
        self._thresh_lbl = ttk.Label(
            thresh_frame, text=f"{int(round(self.thresh_var.get() * 100))}%", width=6
        )
        self._thresh_lbl.pack(side=tk.LEFT, padx=(8, 0))

    def _build_colors_tab(self) -> None:
        tab = ttk.Frame(self.notebook, padding=14)
        self.notebook.add(tab, text="Color Schemes")

        self.nuc_scheme_var = tk.StringVar(value=self._working.nuc_scheme)
        self.aa_scheme_var = tk.StringVar(value=self._working.aa_scheme)

        ttk.Label(tab, text="Nucleotide Palette:").grid(
            row=0, column=0, sticky=tk.W, pady=4, padx=(0, 10)
        )
        nuc_cb = ttk.Combobox(
            tab,
            textvariable=self.nuc_scheme_var,
            values=list(NUC_COLOR_SCHEMES.keys()),
            width=22,
            state="readonly",
        )
        nuc_cb.grid(row=0, column=1, sticky=tk.W, pady=4)
        nuc_cb.bind("<<ComboboxSelected>>", lambda _e: self._refresh_nuc_swatches())

        ttk.Button(
            tab,
            text="Clear Custom Base Overrides",
            command=self._clear_nuc_overrides,
        ).grid(row=0, column=2, sticky=tk.W, padx=(10, 0))

        self._nuc_swatch_frame = ttk.LabelFrame(
            tab, text="Nucleotide Foreground Colors (click to customize)", padding=8
        )
        self._nuc_swatch_frame.grid(row=1, column=0, columnspan=3, sticky="ew", pady=(4, 12))
        self._nuc_buttons: dict[str, tk.Button] = {}
        for idx, base in enumerate(("A", "C", "G", "T", "U", "N", "-")):
            btn = tk.Button(
                self._nuc_swatch_frame,
                text=base,
                width=5,
                font=("Courier New", 10, "bold"),
                command=lambda b=base: self._pick_nuc_color(b),
            )
            btn.grid(row=0, column=idx, padx=4, pady=2)
            self._nuc_buttons[base] = btn
        self._refresh_nuc_swatches()

        ttk.Label(tab, text="Amino Acid Palette:").grid(
            row=2, column=0, sticky=tk.W, pady=4, padx=(0, 10)
        )
        ttk.Combobox(
            tab,
            textvariable=self.aa_scheme_var,
            values=list(AA_COLOR_SCHEMES.keys()),
            width=22,
            state="readonly",
        ).grid(row=2, column=1, sticky=tk.W, pady=4)

        feat_frame = ttk.LabelFrame(
            tab, text="Default Feature Category Colors", padding=8
        )
        feat_frame.grid(row=3, column=0, columnspan=3, sticky="nsew", pady=(10, 0))
        tab.rowconfigure(3, weight=1)
        tab.columnconfigure(2, weight=1)

        self._feat_cat_var = tk.StringVar(value="CDS")
        cats = sorted(DEFAULT_FEATURE_COLORS.keys(), key=str.lower)
        ttk.Label(feat_frame, text="Category:").pack(side=tk.LEFT, padx=(0, 6))
        cat_cb = ttk.Combobox(
            feat_frame, textvariable=self._feat_cat_var, values=cats, width=26, state="readonly"
        )
        cat_cb.pack(side=tk.LEFT, padx=(0, 8))
        cat_cb.bind("<<ComboboxSelected>>", lambda _e: self._refresh_feat_swatch())

        self._feat_swatch_btn = tk.Button(
            feat_frame,
            text="Choose Color...",
            width=16,
            command=self._pick_feature_color,
        )
        self._feat_swatch_btn.pack(side=tk.LEFT)
        self._refresh_feat_swatch()

    def _refresh_nuc_swatches(self) -> None:
        self._working.nuc_scheme = self.nuc_scheme_var.get()
        resolved = self._working.resolved_nuc_colors()
        for base, btn in self._nuc_buttons.items():
            bg, fg = resolved.get(base, ("#ffffff", "#212121"))
            btn.configure(bg=bg, fg=fg, activebackground=bg, activeforeground=fg)

    def _pick_nuc_color(self, base: str) -> None:
        resolved = self._working.resolved_nuc_colors()
        cur_bg, cur_fg = resolved.get(base, ("#ffffff", "#212121"))
        chosen = colorchooser.askcolor(
            color=cur_fg, title=f"Choose Text Color for '{base}'", parent=self
        )
        if chosen and chosen[1]:
            self._working.custom_nuc_colors[base] = (cur_bg, chosen[1].lower())
            self._refresh_nuc_swatches()

    def _clear_nuc_overrides(self) -> None:
        self._working.custom_nuc_colors.clear()
        self._refresh_nuc_swatches()

    def _refresh_feat_swatch(self) -> None:
        cat = self._feat_cat_var.get()
        col = self._working.feature_colors.get(cat, DEFAULT_FEATURE_COLORS.get(cat, "#1565c0"))
        self._feat_swatch_btn.configure(bg=col, fg="#ffffff", activebackground=col)

    def _pick_feature_color(self) -> None:
        cat = self._feat_cat_var.get()
        cur = self._working.feature_colors.get(cat, "#1565c0")
        chosen = colorchooser.askcolor(
            color=cur, title=f"Choose Color for '{cat}'", parent=self
        )
        if chosen and chosen[1]:
            self._working.feature_colors[cat] = chosen[1].lower()
            self._refresh_feat_swatch()

    def _build_tools_tab(self) -> None:
        tab = ttk.Frame(self.notebook, padding=14)
        self.notebook.add(tab, text="External Tools & APIs")

        ttk.Label(
            tab,
            text="Leave blank to auto-detect from pybioedit/bin or system PATH:",
            font=("TkDefaultFont", 9, "italic"),
        ).grid(row=0, column=0, columnspan=4, sticky=tk.W, pady=(0, 8))

        self._tool_vars: dict[str, tk.StringVar] = {}
        self._tool_status_lbls: dict[str, ttk.Label] = {}

        for row_idx, tool_key in enumerate(EXTERNAL_TOOL_KEYS, start=1):
            ttk.Label(tab, text=f"{tool_key}:").grid(
                row=row_idx, column=0, sticky=tk.W, pady=3, padx=(0, 8)
            )
            var = tk.StringVar(value=self._working.tool_paths.get(tool_key, ""))
            self._tool_vars[tool_key] = var
            ent = ttk.Entry(tab, textvariable=var, width=42)
            ent.grid(row=row_idx, column=1, sticky="ew", pady=3)
            ttk.Button(
                tab,
                text="Browse...",
                width=9,
                command=lambda k=tool_key: self._browse_tool(k),
            ).grid(row=row_idx, column=2, padx=(6, 6), pady=3)
            st_lbl = ttk.Label(tab, text="", width=14)
            st_lbl.grid(row=row_idx, column=3, sticky=tk.W, pady=3)
            self._tool_status_lbls[tool_key] = st_lbl
            self._update_tool_status(tool_key)

        sep_row = len(EXTERNAL_TOOL_KEYS) + 1
        ttk.Separator(tab, orient=tk.HORIZONTAL).grid(
            row=sep_row, column=0, columnspan=4, sticky="ew", pady=10
        )

        self.ncbi_email_var = tk.StringVar(value=self._working.ncbi_email)
        self.ncbi_api_key_var = tk.StringVar(value=self._working.ncbi_api_key)
        self.verify_ssl_var = tk.BooleanVar(value=self._working.verify_ssl)

        ttk.Label(tab, text="NCBI Contact Email:").grid(
            row=sep_row + 1, column=0, sticky=tk.W, pady=4, padx=(0, 8)
        )
        ttk.Entry(tab, textvariable=self.ncbi_email_var, width=42).grid(
            row=sep_row + 1, column=1, sticky="ew", pady=4
        )

        ttk.Label(tab, text="NCBI API Key (optional):").grid(
            row=sep_row + 2, column=0, sticky=tk.W, pady=4, padx=(0, 8)
        )
        ttk.Entry(tab, textvariable=self.ncbi_api_key_var, width=42).grid(
            row=sep_row + 2, column=1, sticky="ew", pady=4
        )

        ttk.Checkbutton(
            tab,
            text="Verify HTTPS/SSL certificates (uncheck if corporate proxy / local issuer blocks API)",
            variable=self.verify_ssl_var,
        ).grid(row=sep_row + 3, column=0, columnspan=3, sticky=tk.W, pady=(6, 2))
        tab.columnconfigure(1, weight=1)

    def _browse_tool(self, tool_key: str) -> None:
        path = filedialog.askopenfilename(
            title=f"Select {tool_key} executable",
            parent=self,
        )
        if path:
            self._tool_vars[tool_key].set(path)
            self._update_tool_status(tool_key)

    def _update_tool_status(self, tool_key: str) -> None:
        found = find_aligner_executable(tool_key, self._tool_vars[tool_key].get())
        lbl = self._tool_status_lbls[tool_key]
        if found:
            lbl.configure(text="Found", foreground="#2e7d32")
        else:
            lbl.configure(text="Not found", foreground="#757575")

    def _build_shortcuts_tab(self) -> None:
        tab = ttk.Frame(self.notebook, padding=14)
        self.notebook.add(tab, text="Keyboard Shortcuts")

        top = ttk.Frame(tab)
        top.pack(fill=tk.X, pady=(0, 6))
        ttk.Label(
            top,
            text="Select an action and enter a Tk key sequence (e.g., <Control-s>, <Control-Shift-X>, <F5>):",
        ).pack(side=tk.LEFT)

        tree_frame = ttk.Frame(tab)
        tree_frame.pack(fill=tk.BOTH, expand=True)

        self._kb_tree = ttk.Treeview(
            tree_frame, columns=("action", "shortcut"), show="headings", selectmode="browse"
        )
        self._kb_tree.heading("action", text="Action")
        self._kb_tree.heading("shortcut", text="Tk Shortcut")
        self._kb_tree.column("action", width=360, anchor=tk.W)
        self._kb_tree.column("shortcut", width=220, anchor=tk.W)

        vbar = ttk.Scrollbar(tree_frame, orient=tk.VERTICAL, command=self._kb_tree.yview)
        self._kb_tree.configure(yscrollcommand=vbar.set)
        self._kb_tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        vbar.pack(side=tk.RIGHT, fill=tk.Y)

        for act_id, label in ACTION_LABELS.items():
            seq = self._working.keybindings.get(act_id, DEFAULT_KEYBINDINGS[act_id])
            self._kb_tree.insert("", tk.END, iid=act_id, values=(label, seq))

        edit_bar = ttk.Frame(tab, padding=(0, 8, 0, 0))
        edit_bar.pack(fill=tk.X)
        ttk.Label(edit_bar, text="Binding:").pack(side=tk.LEFT, padx=(0, 6))
        self._kb_entry_var = tk.StringVar()
        ttk.Entry(edit_bar, textvariable=self._kb_entry_var, width=24).pack(
            side=tk.LEFT, padx=(0, 6)
        )
        ttk.Button(edit_bar, text="Update Selected", command=self._apply_kb_edit).pack(
            side=tk.LEFT, padx=(0, 6)
        )
        ttk.Button(edit_bar, text="Reset Shortcuts", command=self._reset_kb_defaults).pack(
            side=tk.RIGHT
        )

        self._kb_tree.bind("<<TreeviewSelect>>", self._on_kb_select)

    def _on_kb_select(self, _event=None) -> None:
        sel = self._kb_tree.selection()
        if sel:
            act_id = sel[0]
            self._kb_entry_var.set(self._working.keybindings.get(act_id, ""))

    def _apply_kb_edit(self) -> None:
        sel = self._kb_tree.selection()
        if not sel:
            return
        act_id = sel[0]
        raw_seq = self._kb_entry_var.get().strip()
        if not validate_tk_shortcut(raw_seq):
            messagebox.showwarning(
                "Invalid Shortcut",
                "Shortcut must be enclosed in angle brackets without spaces, e.g. '<Control-e>' or '<F6>'.",
                parent=self,
            )
            return
        self._working.keybindings[act_id] = raw_seq
        self._kb_tree.item(act_id, values=(ACTION_LABELS[act_id], raw_seq))

    def _reset_kb_defaults(self) -> None:
        self._working.keybindings = dict(DEFAULT_KEYBINDINGS)
        for act_id, label in ACTION_LABELS.items():
            self._kb_tree.item(act_id, values=(label, DEFAULT_KEYBINDINGS[act_id]))

    def _on_reset_all(self) -> None:
        self._working = UserPreferences()
        self.ui_theme_var.set(self._working.ui_theme)
        self.font_family_var.set(self._working.font_family)
        self.font_size_var.set(self._working.font_size)
        self.ui_scale_var.set(self._working.ui_scale)
        self.auto_hidpi_var.set(self._working.auto_hidpi)
        self.cell_w_var.set(self._working.default_cell_w)
        self.cell_h_var.set(self._working.default_cell_h)
        self.shade_mode_var.set(self._working.default_shade_mode)
        self.thresh_var.set(self._working.consensus_threshold)
        self.nuc_scheme_var.set(self._working.nuc_scheme)
        self.aa_scheme_var.set(self._working.aa_scheme)
        self._refresh_nuc_swatches()
        self._refresh_feat_swatch()
        for k in EXTERNAL_TOOL_KEYS:
            self._tool_vars[k].set("")
            self._update_tool_status(k)
        self.ncbi_email_var.set("")
        self.ncbi_api_key_var.set("")
        self.verify_ssl_var.set(True)
        self._reset_kb_defaults()

    def _on_save(self) -> None:
        conflicts = detect_shortcut_conflicts(self._working.keybindings)
        if conflicts:
            first_seq, acts = next(iter(conflicts.items()))
            names = ", ".join(ACTION_LABELS.get(a, a) for a in acts)
            messagebox.showwarning(
                "Duplicate Shortcut Conflict",
                f"Shortcut '{first_seq}' is assigned to multiple actions:\n{names}\n\nPlease resolve before saving.",
                parent=self,
            )
            return

        self._working.ui_theme = self.ui_theme_var.get()
        self._working.font_family = self.font_family_var.get().strip() or "Courier New"
        self._working.font_size = int(self.font_size_var.get())
        self._working.ui_scale = max(0.75, min(3.0, float(self.ui_scale_var.get())))
        self._working.auto_hidpi = bool(self.auto_hidpi_var.get())
        self._working.default_cell_w = int(self.cell_w_var.get())
        self._working.default_cell_h = int(self.cell_h_var.get())
        self._working.default_shade_mode = self.shade_mode_var.get()
        self._working.consensus_threshold = float(self.thresh_var.get())
        self._working.nuc_scheme = self.nuc_scheme_var.get()
        self._working.aa_scheme = self.aa_scheme_var.get()
        for k in EXTERNAL_TOOL_KEYS:
            self._working.tool_paths[k] = self._tool_vars[k].get().strip()
        self._working.ncbi_email = self.ncbi_email_var.get().strip()
        self._working.ncbi_api_key = self.ncbi_api_key_var.get().strip()
        self._working.verify_ssl = bool(self.verify_ssl_var.get())

        save_preferences(self._working)
        if self._on_apply is not None:
            self._on_apply(self._working.clone())
        self.destroy()
