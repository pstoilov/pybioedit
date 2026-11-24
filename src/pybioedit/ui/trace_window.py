"""Sanger Chromatogram Trace Viewer & Base-Call Peak Editor Window."""
from __future__ import annotations

from ..variant_caller import (
    VariantCall,
    call_variants_against_reference,
    format_variants_tsv,
)

import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from typing import TYPE_CHECKING

from ..constants import TRACE_COLORS
from ..io.trace_io import encode_scf_v3, load_chromatogram_file
from ..models import ChromatogramData, SequenceRecord

if TYPE_CHECKING:
    from .main_window import PyBioEditWindow


class ChromatogramWindow(tk.Toplevel):
    def jump_to_peak(self, peak_idx: int) -> None:
        if not (0 <= peak_idx < len(self.chrom.bases)):
            return
        self.selected_peak = peak_idx
        pk_sample = self.chrom.peak_locs[peak_idx]
        vis_samples = int(max(1, self.canvas.winfo_width()) / self.px_per_sample)
        self.scroll_sample = max(0, pk_sample - vis_samples // 2)
        self.redraw()

    def open_variant_caller(self) -> None:
        if not self.app.records:
            messagebox.showinfo(
                "No Reference",
                "Load or paste at least one reference sequence in the main alignment window first.",
                parent=self,
            )
            return
        VariantCallerDialog(self)
    def __init__(self, parent: PyBioEditWindow, chrom: ChromatogramData):
        super().__init__(parent)
        self.app = parent
        self.chrom = chrom
        self.title(f"Sanger Trace & Peak Editor — {chrom.name}")
        self.geometry("1160x540")
        self.minsize(820, 420)

        self.px_per_sample = 2.5
        self.y_gain = 1.0
        self.scroll_sample = 0
        self.selected_peak = 0
        self.last_clicked_sample = 0

        self.show_a = tk.BooleanVar(value=True)
        self.show_c = tk.BooleanVar(value=True)
        self.show_g = tk.BooleanVar(value=True)
        self.show_t = tk.BooleanVar(value=True)

        self._build_ui()
        self._bind_events()
        self.after(50, self.redraw)

    def _build_ui(self) -> None:
        tb = ttk.Frame(self, padding=(6, 4))
        tb.pack(side=tk.TOP, fill=tk.X)

        ttk.Button(tb, text="Open .ab1/.scf", command=self.open_trace).pack(side=tk.LEFT, padx=2)
        ttk.Button(tb, text="Save .scf", command=self.save_scf).pack(side=tk.LEFT, padx=2)
        ttk.Button(tb, text="Send to Alignment", command=self.send_to_alignment).pack(
            side=tk.LEFT, padx=4
        )
        ttk.Button(
            tb, text="Align & Call Variants", command=self.open_variant_caller
        ).pack(side=tk.LEFT, padx=4)

        ttk.Separator(tb, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=6)

        ttk.Label(tb, text="Channels:").pack(side=tk.LEFT, padx=(0, 4))
        for base, var in (
            ("A", self.show_a),
            ("C", self.show_c),
            ("G", self.show_g),
            ("T", self.show_t),
        ):
            ttk.Checkbutton(tb, text=base, variable=var, command=self.redraw).pack(
                side=tk.LEFT, padx=2
            )

        ttk.Separator(tb, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=6)

        ttk.Button(tb, text="RevComp Trace", command=self.reverse_complement_trace).pack(
            side=tk.LEFT, padx=2
        )
        ttk.Button(tb, text="Trim Q<20", command=self.auto_trim_quality).pack(
            side=tk.LEFT, padx=2
        )
        ttk.Button(tb, text="Reset Trim", command=self.reset_trim).pack(side=tk.LEFT, padx=2)

        ttk.Separator(tb, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=6)

        ttk.Button(tb, text="Change Base...", command=self.prompt_change_base).pack(
            side=tk.LEFT, padx=2
        )
        ttk.Button(tb, text="Add Base", command=lambda: self.add_base_at_sample(self.last_clicked_sample, "AUTO")).pack(
            side=tk.LEFT, padx=2
        )
        ttk.Button(tb, text="Delete Base", command=self._delete_selected_peak).pack(
            side=tk.LEFT, padx=2
        )

        ttk.Button(tb, text="Gain +", width=6, command=lambda: self._adjust_gain(1.25)).pack(
            side=tk.RIGHT, padx=2
        )
        ttk.Button(tb, text="Gain -", width=6, command=lambda: self._adjust_gain(0.8)).pack(
            side=tk.RIGHT, padx=2
        )
        ttk.Button(tb, text="X +", width=5, command=lambda: self._adjust_xzoom(1.25)).pack(
            side=tk.RIGHT, padx=2
        )
        ttk.Button(tb, text="X -", width=5, command=lambda: self._adjust_xzoom(0.8)).pack(
            side=tk.RIGHT, padx=2
        )

        body = ttk.Frame(self)
        body.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.canvas = tk.Canvas(body, bg="#ffffff", highlightthickness=0)
        self.hbar = ttk.Scrollbar(body, orient=tk.HORIZONTAL, command=self._on_hscroll)
        self.canvas.pack(side=tk.TOP, fill=tk.BOTH, expand=True)
        self.hbar.pack(side=tk.BOTTOM, fill=tk.X)

        self.status_var = tk.StringVar()
        ttk.Label(
            self, textvariable=self.status_var, relief=tk.SUNKEN, anchor=tk.W, padding=(6, 2)
        ).pack(side=tk.BOTTOM, fill=tk.X)

    def _bind_events(self) -> None:
        self.canvas.bind("<Configure>", lambda e: self.redraw())
        self.canvas.bind("<Button-1>", self._on_click)
        self.canvas.bind("<Button-3>", self._on_right_click)
        self.canvas.bind("<Button-2>", self._on_right_click)
        self.canvas.bind("<MouseWheel>", self._on_wheel)
        self.canvas.bind("<Button-4>", lambda e: self._scroll_samples(-40))
        self.canvas.bind("<Button-5>", lambda e: self._scroll_samples(40))
        self.bind("<Left>", lambda e: self._step_peak(-1))
        self.bind("<Right>", lambda e: self._step_peak(1))
        self.bind("<Delete>", lambda e: self._delete_selected_peak())
        self.bind("<BackSpace>", lambda e: self._delete_selected_peak())
        self.bind("<Insert>", lambda e: self._insert_base_at_click())
        self.canvas.bind("<Key>", self._on_key_edit)
        self.bind("<Key>", self._on_key_edit)

    def _adjust_xzoom(self, factor: float) -> None:
        self.px_per_sample = max(0.5, min(14.0, self.px_per_sample * factor))
        self.redraw()

    def _adjust_gain(self, factor: float) -> None:
        self.y_gain = max(0.15, min(15.0, self.y_gain * factor))
        self.redraw()

    def _on_hscroll(self, *args) -> None:
        total = max(1, self.chrom.num_samples)
        if args[0] == "moveto":
            self.scroll_sample = int(float(args[1]) * total)
        elif args[0] == "scroll":
            self.scroll_sample += int(args[1]) * 30
        self.scroll_sample = max(0, min(total - 1, self.scroll_sample))
        self.redraw()

    def _scroll_samples(self, delta: int) -> None:
        total = max(1, self.chrom.num_samples)
        self.scroll_sample = max(0, min(total - 1, self.scroll_sample + delta))
        self.redraw()

    def _on_wheel(self, event) -> None:
        self._scroll_samples(-40 if event.delta > 0 else 40)

    def _step_peak(self, delta: int) -> None:
        if not self.chrom.bases:
            return
        self.selected_peak = max(
            0, min(len(self.chrom.bases) - 1, self.selected_peak + delta)
        )
        pk_sample = self.chrom.peak_locs[self.selected_peak]
        vis_samples = int(max(1, self.canvas.winfo_width()) / self.px_per_sample)
        if pk_sample < self.scroll_sample + 20:
            self.scroll_sample = max(0, pk_sample - 40)
        elif pk_sample > self.scroll_sample + vis_samples - 20:
            self.scroll_sample = max(0, pk_sample - vis_samples + 60)
        self.redraw()

    def _on_click(self, event) -> None:
        self.canvas.focus_set()
        clicked_sample = int(self.scroll_sample + event.x / self.px_per_sample)
        self.last_clicked_sample = max(0, min(self.chrom.num_samples - 1, clicked_sample))

        if self.chrom.peak_locs:
            self.selected_peak = min(
                range(len(self.chrom.peak_locs)),
                key=lambda i: abs(self.chrom.peak_locs[i] - clicked_sample),
            )
        self.redraw()

    def _infer_dominant_base_at_sample(self, sample_pos: int) -> str:
        """Infer the highest-amplitude trace channel at/adjacent to `sample_pos`, defaulting to 'N'."""
        best_base = "N"
        best_val = 0
        for b in ("A", "C", "G", "T"):
            arr = self.chrom.traces.get(b, [])
            if not arr:
                continue
            lo = max(0, sample_pos - 1)
            hi = min(len(arr), sample_pos + 2)
            if lo < hi:
                peak_v = max(arr[lo:hi])
                if peak_v > best_val:
                    best_val = peak_v
                    best_base = b
        return best_base

    def change_base_call(self, new_base: str, peak_idx: int | None = None) -> bool:
        """Change the base call at `peak_idx` (or `self.selected_peak`) to a valid base/IUPAC code."""
        ch = (new_base or "").strip().upper()
        if ch not in "ACGTRYSWKMBDHVN":
            return False
        idx = self.selected_peak if peak_idx is None else peak_idx
        if not self.chrom.bases and idx == 0:
            self.chrom.bases.append(ch)
            self.chrom.peak_locs.append(max(0, self.last_clicked_sample))
            self.chrom.qualities.append(25)
            self.chrom.trim_right = len(self.chrom.bases)
            self.chrom.edited_indices.add(0)
            self.selected_peak = 0
            self.redraw()
            return True
        if not (0 <= idx < len(self.chrom.bases)):
            return False
        self.chrom.bases[idx] = ch
        self.chrom.edited_indices.add(idx)
        self.selected_peak = idx
        self.redraw()
        return True

    def prompt_change_base(self) -> None:
        """Open a quick dialog to set or replace the base call at the selected peak."""
        if not self.chrom.bases:
            messagebox.showinfo("No Base Selected", "Use 'Add Base' to call a base first.", parent=self)
            return
        cur_b = self.chrom.bases[self.selected_peak] if 0 <= self.selected_peak < len(self.chrom.bases) else "N"
        dlg = tk.Toplevel(self)
        dlg.title("Change Base Call")
        dlg.resizable(False, False)
        dlg.transient(self)
        dlg.grab_set()

        frame = ttk.Frame(dlg, padding=12)
        frame.pack(fill=tk.BOTH, expand=True)
        ttk.Label(
            frame,
            text=f"Base #{self.selected_peak + 1} (current: {cur_b}) — enter A, C, G, T, N, or IUPAC:",
        ).pack(anchor=tk.W, pady=(0, 6))

        var = tk.StringVar(value=cur_b)
        ent = ttk.Entry(frame, textvariable=var, width=10, font=("Courier New", 11, "bold"))
        ent.pack(anchor=tk.W, pady=(0, 10))
        ent.select_range(0, tk.END)
        ent.focus_set()

        def _apply(_e=None) -> None:
            if not self.change_base_call(var.get(), self.selected_peak):
                messagebox.showwarning(
                    "Invalid Base",
                    "Enter a valid nucleotide or IUPAC code (A, C, G, T, R, Y, S, W, K, M, B, D, H, V, N).",
                    parent=dlg,
                )
                return
            dlg.destroy()

        ent.bind("<Return>", _apply)
        btns = ttk.Frame(frame)
        btns.pack(fill=tk.X)
        ttk.Button(btns, text="Apply", command=_apply).pack(side=tk.RIGHT, padx=(6, 0))
        ttk.Button(btns, text="Cancel", command=dlg.destroy).pack(side=tk.RIGHT)

    def add_base_at_sample(self, sample_pos: int, base_ch: str = "AUTO") -> int:
        """Insert a missed/uncalled base at `sample_pos` in sorted peak-location order."""
        n_samp = max(0, self.chrom.num_samples)
        clamped_sample = max(0, min(max(0, n_samp - 1), int(sample_pos))) if n_samp > 0 else max(0, int(sample_pos))

        ch = (base_ch or "N").strip().upper()
        if ch == "AUTO":
            ch = self._infer_dominant_base_at_sample(clamped_sample)
        elif ch not in "ACGTRYSWKMBDHVN":
            ch = "N"

        insert_idx = 0
        while (
            insert_idx < len(self.chrom.peak_locs)
            and self.chrom.peak_locs[insert_idx] < clamped_sample
        ):
            insert_idx += 1

        # Pad qualities list if shorter than peak_locs so indices stay aligned
        while len(self.chrom.qualities) < len(self.chrom.peak_locs):
            self.chrom.qualities.append(25)

        inferred_q = 25
        if 0 <= clamped_sample < len(self.chrom.qualities):
            inferred_q = self.chrom.qualities[clamped_sample]

        self.chrom.bases.insert(insert_idx, ch)
        self.chrom.peak_locs.insert(insert_idx, clamped_sample)
        self.chrom.qualities.insert(insert_idx, inferred_q)
        if self.chrom.trim_right is not None:
            self.chrom.trim_right = max(self.chrom.trim_right, insert_idx + 1)

        self.chrom.edited_indices = {
            i + 1 if i >= insert_idx else i for i in self.chrom.edited_indices
        }
        self.chrom.edited_indices.add(insert_idx)
        self.selected_peak = insert_idx
        self.last_clicked_sample = clamped_sample
        self.redraw()
        return insert_idx

    def _on_right_click(self, event) -> None:
        self.canvas.focus_set()
        clicked_sample = int(self.scroll_sample + event.x / max(0.25, self.px_per_sample))
        if self.chrom.num_samples > 0:
            clicked_sample = max(0, min(self.chrom.num_samples - 1, clicked_sample))
        self.last_clicked_sample = clicked_sample
        if self.chrom.peak_locs:
            self.selected_peak = min(
                range(len(self.chrom.peak_locs)),
                key=lambda i: abs(self.chrom.peak_locs[i] - clicked_sample),
            )
            self.redraw()

        menu = tk.Menu(self, tearoff=0)
        if self.chrom.bases and 0 <= self.selected_peak < len(self.chrom.bases):
            cur_b = self.chrom.bases[self.selected_peak]
            menu.add_command(
                label=f"Change Base #{self.selected_peak + 1} ('{cur_b}')...",
                command=self.prompt_change_base,
            )
            for b_opt in ("A", "C", "G", "T", "N"):
                menu.add_command(
                    label=f"Set Base #{self.selected_peak + 1} to {b_opt}",
                    command=lambda bb=b_opt: self.change_base_call(bb, self.selected_peak),
                )
            menu.add_separator()
        menu.add_command(
            label=f"Add Base at Sample {clicked_sample} (Auto Peak)",
            command=lambda sp=clicked_sample: self.add_base_at_sample(sp, "AUTO"),
        )
        menu.add_command(
            label=f"Add Base 'N' at Sample {clicked_sample}",
            command=lambda sp=clicked_sample: self.add_base_at_sample(sp, "N"),
        )
        if self.chrom.bases and 0 <= self.selected_peak < len(self.chrom.bases):
            menu.add_separator()
            menu.add_command(
                label=f"Delete Selected Base #{self.selected_peak + 1}",
                command=self._delete_selected_peak,
            )

        try:
            menu.tk_popup(event.x_root, event.y_root)
        finally:
            menu.grab_release()

    def _on_key_edit(self, event) -> None:
        if getattr(event, "state", 0) & 0x0004:  # Ignore Ctrl+<key> shortcuts
            return
        ch = (event.char or "").upper()
        if not ch or ch not in "ACGTRYSWKMBDHVN":
            return
        self.change_base_call(ch, self.selected_peak)
        self._step_peak(1)

    def _delete_selected_peak(self) -> None:
        if not (0 <= self.selected_peak < len(self.chrom.bases)):
            return
        idx = self.selected_peak
        del self.chrom.bases[idx]
        if idx < len(self.chrom.peak_locs):
            del self.chrom.peak_locs[idx]
        if idx < len(self.chrom.qualities):
            del self.chrom.qualities[idx]
        if self.chrom.trim_right is not None:
            self.chrom.trim_right = min(self.chrom.trim_right, len(self.chrom.bases))
        self.chrom.edited_indices = {
            i - 1 if i > idx else i for i in self.chrom.edited_indices if i != idx
        }
        self.selected_peak = max(0, min(self.selected_peak, len(self.chrom.bases) - 1))
        self.redraw()

    def _insert_base_at_click(self) -> None:
        self.add_base_at_sample(self.last_clicked_sample, "AUTO")

    def reverse_complement_trace(self) -> None:
        total_b = len(self.chrom.bases)
        self.chrom.reverse_complement()
        if total_b > 0:
            self.selected_peak = max(0, total_b - 1 - self.selected_peak)
        self.redraw()

    def auto_trim_quality(self) -> None:
        self.chrom.auto_trim_quality(min_q=20)
        self.redraw()

    def reset_trim(self) -> None:
        self.chrom.trim_left = 0
        self.chrom.trim_right = len(self.chrom.bases)
        self.redraw()

    def redraw(self) -> None:
        self.canvas.delete("all")
        cw = self.canvas.winfo_width()
        ch = self.canvas.winfo_height()
        if cw <= 20 or ch <= 60:
            return

        total_samples = self.chrom.num_samples
        vis_samples = int(cw / self.px_per_sample) + 2
        end_sample = min(total_samples, self.scroll_sample + vis_samples)

        if total_samples > 0:
            self.hbar.set(
                self.scroll_sample / total_samples,
                min(1.0, end_sample / total_samples),
            )

        top_band_h = 68
        trace_bot = ch - 14
        trace_h = max(20, trace_bot - (top_band_h + 6))
        max_amp = max(1, self.chrom.max_amplitude)
        trim_r = (
            self.chrom.trim_right
            if self.chrom.trim_right is not None
            else len(self.chrom.bases)
        )

        self.canvas.create_rectangle(0, 0, cw, top_band_h, fill="#f5f7f8", outline="#cfd8dc")

        for idx, pk in enumerate(self.chrom.peak_locs):
            if pk < self.scroll_sample - 10 or pk > end_sample + 10:
                continue
            x = (pk - self.scroll_sample) * self.px_per_sample
            is_trimmed = idx < self.chrom.trim_left or idx >= trim_r
            is_sel = idx == self.selected_peak
            is_edited = idx in self.chrom.edited_indices

            if is_trimmed:
                self.canvas.create_rectangle(x - 5, 0, x + 5, ch, fill="#eceff1", outline="")

            if is_sel:
                self.canvas.create_rectangle(
                    x - 8, 2, x + 8, top_band_h - 2, fill="#fff9c4", outline="#fbc02d", width=1.5
                )

            self.canvas.create_line(
                x,
                top_band_h,
                x,
                trace_bot,
                fill="#90a4ae" if is_sel else "#e0e0e0",
                dash=(2, 3),
            )

            pos_1 = idx + 1
            if pos_1 == 1 or pos_1 % 10 == 0:
                self.canvas.create_text(
                    x, 10, text=str(pos_1), font=("TkDefaultFont", 8), fill="#455a64"
                )

            q = self.chrom.qualities[idx] if idx < len(self.chrom.qualities) else 20
            q_h = min(22, int((q / 60.0) * 22))
            q_color = "#43a047" if q >= 20 else "#e53935"
            self.canvas.create_rectangle(x - 3, 42 - q_h, x + 3, 42, fill=q_color, outline="")

            base_ch = self.chrom.bases[idx]
            b_color = "#d84315" if is_edited else TRACE_COLORS.get(base_ch, "#6a1b9a")
            if is_trimmed:
                b_color = "#9e9e9e"
            self.canvas.create_text(
                x, 56, text=base_ch, font=("Courier New", 11, "bold"), fill=b_color
            )

        vis_map = {
            "A": self.show_a.get(),
            "C": self.show_c.get(),
            "G": self.show_g.get(),
            "T": self.show_t.get(),
        }
        for base in ("A", "C", "G", "T"):
            if not vis_map[base]:
                continue
            arr = self.chrom.traces.get(base, [])
            if not arr:
                continue
            pts = []
            s_start = max(0, self.scroll_sample)
            s_end = min(len(arr), end_sample)
            for s in range(s_start, s_end):
                x = (s - self.scroll_sample) * self.px_per_sample
                norm_y = (arr[s] / max_amp) * self.y_gain
                y = trace_bot - min(trace_h, norm_y * trace_h)
                pts.extend((x, y))
            if len(pts) >= 4:
                self.canvas.create_line(*pts, fill=TRACE_COLORS[base], width=1.6, smooth=False)

        if self.chrom.bases and 0 <= self.selected_peak < len(self.chrom.bases):
            b = self.chrom.bases[self.selected_peak]
            q = (
                self.chrom.qualities[self.selected_peak]
                if self.selected_peak < len(self.chrom.qualities)
                else 0
            )
            pk = self.chrom.peak_locs[self.selected_peak]
            self.status_var.set(
                f"Trace: {self.chrom.name} | Base {self.selected_peak + 1}/{len(self.chrom.bases)}: '{b}' "
                f"(Phred Q={q}, Sample={pk}) | Trim: [{self.chrom.trim_left + 1}..{trim_r}] | "
                f"Type A/C/G/T/IUPAC to edit peak, Insert/Del to add/remove peak"
            )

    def open_trace(self) -> None:
        path = filedialog.askopenfilename(
            title="Open Sanger Chromatogram",
            filetypes=[("Sanger Traces", "*.ab1 *.abi *.scf"), ("All Files", "*.*")],
        )
        if not path:
            return
        try:
            self.chrom = load_chromatogram_file(path)
            self.title(f"Sanger Trace & Peak Editor — {self.chrom.name}")
            self.scroll_sample = 0
            self.selected_peak = 0
            self.redraw()
        except Exception as exc:
            messagebox.showerror("Trace Load Error", str(exc), parent=self)

    def save_scf(self) -> None:
        path = filedialog.asksaveasfilename(
            title="Save Edited Trace as SCF v3",
            defaultextension=".scf",
            initialfile=f"{self.chrom.name}_edited.scf",
            filetypes=[("Staden SCF v3", "*.scf")],
        )
        if not path:
            return
        with open(path, "wb") as fh:
            fh.write(encode_scf_v3(self.chrom))
        self.status_var.set(f"Saved SCF v3 trace: {path}")

    def send_to_alignment(self) -> None:
        trimmed_seq = self.chrom.trimmed_sequence
        if not trimmed_seq:
            messagebox.showwarning("Empty Sequence", "Trimmed sequence is empty.", parent=self)
            return
        self.app._push_undo()
        self.app.records.append(SequenceRecord.from_str(self.chrom.name, trimmed_seq))
        self.app.seq_type_var.set("DNA")
        self.app.redraw()
        self.app.status_var.set(
            f"Added trace '{self.chrom.name}' ({len(trimmed_seq)} bp) to alignment."
        )

class VariantCallerDialog(tk.Toplevel):
    """Interactive Reference Alignment & Secondary-Peak Heterozygote/SNP Inspector."""

    def __init__(self, trace_win: ChromatogramWindow):
        super().__init__(trace_win)
        self.trace_win = trace_win
        self.app = trace_win.app
        self.title(f"Variant Caller — {trace_win.chrom.name}")
        self.geometry("920x520")

        self.variants: list[VariantCall] = []
        self.ref_var = tk.StringVar(value=self.app.records[0].name)
        self.ratio_var = tk.DoubleVar(value=0.35)
        self.min_q_var = tk.IntVar(value=15)

        self._build_ui()
        self.run_calling()

    def _build_ui(self) -> None:
        ctrl = ttk.Frame(self, padding=(8, 6))
        ctrl.pack(side=tk.TOP, fill=tk.X)

        ttk.Label(ctrl, text="Reference:").pack(side=tk.LEFT, padx=(0, 4))
        ref_names = [r.name for r in self.app.records]
        ref_cb = ttk.Combobox(
            ctrl, textvariable=self.ref_var, values=ref_names, width=24, state="readonly"
        )
        ref_cb.pack(side=tk.LEFT, padx=(0, 10))
        ref_cb.bind("<<ComboboxSelected>>", lambda e: self.run_calling())

        ttk.Label(ctrl, text="Secondary Peak Ratio ≥").pack(side=tk.LEFT)
        ratio_spin = ttk.Spinbox(
            ctrl, from_=0.15, to=0.95, increment=0.05, textvariable=self.ratio_var, width=5
        )
        ratio_spin.pack(side=tk.LEFT, padx=(4, 10))

        ttk.Label(ctrl, text="Min Phred Q ≥").pack(side=tk.LEFT)
        q_spin = ttk.Spinbox(
            ctrl, from_=0, to=60, increment=5, textvariable=self.min_q_var, width=4
        )
        q_spin.pack(side=tk.LEFT, padx=(4, 10))

        ttk.Button(ctrl, text="Re-Scan", command=self.run_calling).pack(side=tk.LEFT, padx=2)
        ttk.Button(
            ctrl, text="Apply IUPAC Calls to Trace", command=self.apply_iupac_to_trace
        ).pack(side=tk.RIGHT, padx=2)
        ttk.Button(ctrl, text="Export TSV", command=self.export_tsv).pack(side=tk.RIGHT, padx=2)

        # Pairwise alignment preview box with horizontal scrollbar
        aln_frame = ttk.Frame(self)
        aln_frame.pack(side=tk.TOP, fill=tk.X, padx=8, pady=(0, 6))
        self.aln_text = tk.Text(
            aln_frame, height=5, font=("Courier New", 9), bg="#f8f9fa", wrap=tk.NONE
        )
        self.aln_hbar = ttk.Scrollbar(
            aln_frame, orient=tk.HORIZONTAL, command=self.aln_text.xview
        )
        self.aln_text.configure(xscrollcommand=self.aln_hbar.set)
        self.aln_text.pack(side=tk.TOP, fill=tk.X)
        self.aln_hbar.pack(side=tk.TOP, fill=tk.X)

        # Variant table
        cols = ("pos", "hgvs", "type", "ref", "call", "tpos", "primary", "secondary", "ratio", "q")
        self.tree = ttk.Treeview(self, columns=cols, show="headings", height=12)
        headings = {
            "pos": ("Ref Pos", 65),
            "hgvs": ("Variant", 105),
            "type": ("Classification", 105),
            "ref": ("Ref", 45),
            "call": ("Call", 45),
            "tpos": ("Trace Pos", 75),
            "primary": ("Primary Peak", 95),
            "secondary": ("2nd Peak", 95),
            "ratio": ("2nd/1st Ratio", 90),
            "q": ("Phred Q", 65),
        }
        for col_id, (label, width) in headings.items():
            self.tree.heading(col_id, text=label)
            self.tree.column(col_id, width=width, anchor=tk.CENTER)

        self.tree.pack(side=tk.TOP, fill=tk.BOTH, expand=True, padx=8, pady=(0, 8))
        self.tree.bind("<<TreeviewSelect>>", self._on_select_variant)

    def _get_selected_reference(self) -> str:
        target = self.ref_var.get()
        for r in self.app.records:
            if r.name == target:
                return r.sequence_str
        return self.app.records[0].sequence_str

    def run_calling(self) -> None:
        ref_seq = self._get_selected_reference()
        aln_ref, aln_qry, variants = call_variants_against_reference(
            self.trace_win.chrom,
            ref_seq,
            secondary_ratio_threshold=float(self.ratio_var.get()),
            min_phred=int(self.min_q_var.get()),
        )
        self.variants = variants

        # Render midline match/mismatch bars
        mid = "".join(
            "|" if r == q and r != "-" else ("*" if q in "RYSWKMBDHVN" else " ")
            for r, q in zip(aln_ref, aln_qry)
        )
        self.aln_text.configure(state=tk.NORMAL)
        self.aln_text.delete("1.0", tk.END)
        self.aln_text.insert(
            tk.END,
            f"Ref  : {aln_ref}\nMatch: {mid}\nTrace: {aln_qry}\n",
        )
        self.aln_text.configure(state=tk.DISABLED)

        for item in self.tree.get_children():
            self.tree.delete(item)

        for idx, v in enumerate(variants):
            self.tree.insert(
                "",
                tk.END,
                iid=str(idx),
                values=(
                    v.ref_pos,
                    v.hgvs_like,
                    v.variant_type,
                    v.ref_base,
                    v.called_base,
                    v.trace_pos if v.trace_pos is not None else "-",
                    f"{v.primary_channel} ({v.primary_height})",
                    f"{v.secondary_channel} ({v.secondary_height})",
                    f"{v.secondary_ratio:.2f}",
                    v.phred_q,
                ),
            )

    def _on_select_variant(self, _event) -> None:
        sel = self.tree.selection()
        if not sel:
            return
        v = self.variants[int(sel[0])]
        if v.trace_idx is not None:
            self.trace_win.jump_to_peak(v.trace_idx)

    def apply_iupac_to_trace(self) -> None:
        applied = 0
        chrom = self.trace_win.chrom
        for v in self.variants:
            if v.variant_type == "HET_SNP" and v.trace_idx is not None:
                chrom.bases[v.trace_idx] = v.called_base
                chrom.edited_indices.add(v.trace_idx)
                applied += 1
        self.trace_win.redraw()
        messagebox.showinfo(
            "IUPAC Applied",
            f"Updated {applied} heterozygous peak call(s) on the chromatogram.",
            parent=self,
        )

    def export_tsv(self) -> None:
        path = filedialog.asksaveasfilename(
            title="Export Variant Report (TSV)",
            defaultextension=".tsv",
            initialfile=f"{self.trace_win.chrom.name}_variants.tsv",
            filetypes=[("TSV Report", "*.tsv"), ("All Files", "*.*")],
            parent=self,
        )
        if not path:
            return
        tsv = format_variants_tsv(
            self.variants, self.ref_var.get(), self.trace_win.chrom.name
        )
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(tsv)