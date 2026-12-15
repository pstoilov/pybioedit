"""PySide6 Sanger Chromatogram Viewer & Variant Caller backed by TraceController."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Callable

from PySide6.QtCore import QPoint, QPointF, QRectF, QSize, Qt, QUrl, Signal
from PySide6.QtGui import (
    QAction,
    QColor,
    QFont,
    QKeyEvent,
    QMouseEvent,
    QPainter,
    QPainterPath,
    QPen,
    QWheelEvent,
)
from PySide6.QtWidgets import (
    QAbstractItemView,
    QAbstractScrollArea,
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QToolBar,
    QVBoxLayout,
)

from ..config.preferences import UserPreferences, load_preferences
from ..constants import TRACE_COLORS
from ..controllers import TraceController
from ..io.trace_io import encode_scf_v3, load_chromatogram_file
from ..models import ChromatogramData, SequenceRecord
from ..variant_caller import VariantCall, call_variants_against_reference, format_variants_tsv
from .icons import get_qicon, is_dark_ui_theme

DARK_TRACE_COLORS: dict[str, str] = {
    "A": "#69f0ae",
    "C": "#40c4ff",
    "G": "#ffd740",
    "T": "#ff5252",
}


class _QtTraceCanvas(QAbstractScrollArea):
    """QPainter 4-channel Sanger fluorescence trace canvas with Phred bars, keyboard & right-click editing."""

    status_changed = Signal(str)
    context_menu_requested = Signal(object, int)
    trace_mutated = Signal()

    def __init__(
        self,
        controller: TraceController,
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.controller = controller
        self.preferences = preferences or load_preferences()
        self.px_per_sample: float = 2.4
        self.y_gain: float = 1.0
        self.show_channels: dict[str, bool] = {"A": True, "C": True, "G": True, "T": True}
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self._sync_scrollbars()

    def _sync_scrollbars(self) -> None:
        n_samp = self.controller.chrom.num_samples
        vis_samp = max(1, int(self.viewport().width() / max(0.2, self.px_per_sample)))
        hbar = self.horizontalScrollBar()
        hbar.setRange(0, max(0, n_samp - vis_samp))
        hbar.setPageStep(vis_samp)

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._sync_scrollbars()

    def ensure_peak_visible(self, peak_idx: int) -> None:
        locs = self.controller.chrom.peak_locs
        if not (0 <= peak_idx < len(locs)):
            return
        pk = locs[peak_idx]
        vis_samp = max(1, int(self.viewport().width() / max(0.2, self.px_per_sample)))
        cur = self.horizontalScrollBar().value()
        if pk < cur + 15 or pk > cur + vis_samp - 15:
            self.horizontalScrollBar().setValue(max(0, pk - vis_samp // 3))

    def step_peak(self, delta: int) -> None:
        n = len(self.controller.chrom.bases)
        if n <= 0:
            return
        self.controller.selected_peak = max(0, min(n - 1, self.controller.selected_peak + delta))
        self.ensure_peak_visible(self.controller.selected_peak)
        self.trace_mutated.emit()
        self.viewport().update()

    def paintEvent(self, _event) -> None:
        painter = QPainter(self.viewport())
        try:
            painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
            vw, vh = self.viewport().width(), self.viewport().height()
            ui_theme = self.preferences.resolved_ui_theme()
            is_dark = is_dark_ui_theme(self.preferences.ui_theme)
            nuc_colors = self.preferences.resolved_nuc_colors()
            fallback_palette = DARK_TRACE_COLORS if is_dark else TRACE_COLORS
            trace_palette = {
                b: nuc_colors[b][1] if b in nuc_colors else fallback_palette[b]
                for b in ("A", "C", "G", "T")
            }

            painter.fillRect(0, 0, vw, vh, QColor(ui_theme["canvas_bg"]))

            chrom = self.controller.chrom
            n_samp = chrom.num_samples
            if n_samp <= 0:
                return

            start_s = self.horizontalScrollBar().value()
            end_s = min(n_samp, start_s + int(vw / max(0.2, self.px_per_sample)) + 4)

            top_band_h = 68.0
            trace_bot = max(top_band_h + 40.0, float(vh - 14))
            trace_h = max(20.0, trace_bot - (top_band_h + 6.0))
            max_val = max(1, chrom.max_amplitude)
            trim_r = chrom.trim_right if chrom.trim_right is not None else len(chrom.bases)

            # Top header band
            painter.fillRect(QRectF(0, 0, vw, top_band_h), QColor(ui_theme["header_bg"]))
            painter.setPen(QPen(QColor(ui_theme["splitter_fg"]), 1))
            painter.drawLine(0, int(top_band_h), vw, int(top_band_h))

            # Pre-cache theme-aware colors & pens
            trim_bg = QColor("#2b2d30" if is_dark else "#eceff1")
            sel_bg = QColor(ui_theme["block_sel_bg"] if is_dark else "#fff9c4")
            sel_border = QPen(QColor(ui_theme["block_sel_outline"] if is_dark else "#fbc02d"), 1.5)
            guide_sel = QPen(QColor("#546e7a" if is_dark else "#90a4ae"), 1, Qt.PenStyle.DashLine)
            guide_norm = QPen(QColor("#32353b" if is_dark else "#e0e0e0"), 1, Qt.PenStyle.DashLine)
            pos_pen = QPen(QColor(ui_theme["ruler_fg"]))
            q_hi_col = QColor("#66bb6a" if is_dark else "#43a047")
            q_lo_col = QColor("#ef5350" if is_dark else "#e53935")
            trimmed_pen = QPen(QColor("#78909c" if is_dark else "#9e9e9e"))
            default_fg = (
                nuc_colors["N"][1]
                if "N" in nuc_colors
                else ("#ea80fc" if is_dark else "#6a1b9a")
            )
            default_base_pen = QPen(QColor(default_fg))
            base_pens = {k.upper(): QPen(QColor(fg)) for k, (_bg, fg) in nuc_colors.items()}
            for k, v in trace_palette.items():
                base_pens.setdefault(k, QPen(QColor(v)))

            base_font = QFont(self.preferences.font_family or "Courier New", 11, QFont.Weight.Bold)
            pos_font = QFont()
            pos_font.setPointSize(8)

            # Peak guides, trimmed shading, Phred quality bars & base calls
            for idx, b_ch in enumerate(chrom.bases):
                if idx >= len(chrom.peak_locs):
                    break
                pk = chrom.peak_locs[idx]
                if pk < start_s - 10 or pk > end_s + 10:
                    continue
                x = (pk - start_s) * self.px_per_sample
                is_trimmed = idx < chrom.trim_left or idx >= trim_r
                is_sel = idx == self.controller.selected_peak
                is_edited = idx in chrom.edited_indices

                if is_trimmed:
                    painter.fillRect(QRectF(x - 5.0, 0.0, 10.0, float(vh)), trim_bg)

                if is_sel:
                    painter.fillRect(QRectF(x - 8.0, 2.0, 16.0, top_band_h - 4.0), sel_bg)
                    painter.setPen(sel_border)
                    painter.drawRect(QRectF(x - 8.0, 2.0, 16.0, top_band_h - 4.0))

                painter.setPen(guide_sel if is_sel else guide_norm)
                painter.drawLine(int(x), int(top_band_h), int(x), int(trace_bot))

                pos_1 = idx + 1
                if pos_1 == 1 or pos_1 % 10 == 0:
                    painter.setFont(pos_font)
                    painter.setPen(pos_pen)
                    painter.drawText(QRectF(x - 18.0, 2.0, 36.0, 14.0), Qt.AlignmentFlag.AlignCenter, str(pos_1))

                # Phred quality bar
                q = chrom.qualities[idx] if idx < len(chrom.qualities) else 20
                q_h = min(22.0, (q / 60.0) * 22.0)
                painter.fillRect(QRectF(x - 3.0, 42.0 - q_h, 6.0, q_h), q_hi_col if q >= 20 else q_lo_col)

                # Base call letter (always follows active theme / nucleotide color scheme)
                painter.setFont(base_font)
                if is_trimmed:
                    letter_pen = trimmed_pen
                else:
                    letter_pen = base_pens.get(b_ch.upper(), default_base_pen)
                painter.setPen(letter_pen)
                painter.drawText(QRectF(x - 10.0, 44.0, 20.0, 22.0), Qt.AlignmentFlag.AlignCenter, b_ch)
                if is_edited and not is_trimmed:
                    painter.setPen(QPen(letter_pen.color(), 1.5))
                    painter.drawLine(QPointF(x - 5.0, 64.5), QPointF(x + 5.0, 64.5))

            # Draw 4 fluorescence channels
            for base in ("A", "C", "G", "T"):
                if not self.show_channels.get(base, True):
                    continue
                arr = chrom.traces.get(base) or []
                if not arr:
                    continue
                path = QPainterPath()
                started = False
                for s in range(start_s, min(end_s, len(arr))):
                    x = (s - start_s) * self.px_per_sample
                    norm = (arr[s] / float(max_val)) * self.y_gain
                    y = trace_bot - min(trace_h, norm * trace_h)
                    if not started:
                        path.moveTo(QPointF(x, y))
                        started = True
                    else:
                        path.lineTo(QPointF(x, y))
                painter.setPen(QPen(QColor(trace_palette.get(base, "#b0bec5" if is_dark else "#424242")), 1.6))
                painter.drawPath(path)
        finally:
            painter.end()

    def wheelEvent(self, event: QWheelEvent) -> None:
        delta = event.angleDelta().y() or event.angleDelta().x()
        if delta:
            step = -40 if delta > 0 else 40
            hbar = self.horizontalScrollBar()
            hbar.setValue(max(hbar.minimum(), min(hbar.maximum(), hbar.value() + step)))
            event.accept()
            return
        super().wheelEvent(event)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        self.setFocus()
        sample = self.horizontalScrollBar().value() + int(event.position().x() / max(0.2, self.px_per_sample))
        if self.controller.chrom.num_samples > 0:
            sample = max(0, min(self.controller.chrom.num_samples - 1, sample))
        else:
            sample = max(0, sample)
        self.controller.last_clicked_sample = sample
        locs = self.controller.chrom.peak_locs
        if locs:
            nearest = min(range(len(locs)), key=lambda i: abs(locs[i] - sample))
            self.controller.selected_peak = nearest
        self.trace_mutated.emit()
        self.viewport().update()

        if event.button() == Qt.MouseButton.RightButton:
            self.context_menu_requested.emit(event.globalPosition().toPoint(), sample)

    def keyPressEvent(self, event: QKeyEvent) -> None:
        key = event.key()
        mods = event.modifiers()
        if key == Qt.Key.Key_Left:
            self.step_peak(-1)
            return
        if key == Qt.Key.Key_Right:
            self.step_peak(1)
            return
        if key in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace):
            if self.controller.delete_selected_peak():
                self.trace_mutated.emit()
                self.viewport().update()
            return
        if key == Qt.Key.Key_Insert:
            self.controller.add_base_at_sample(self.controller.last_clicked_sample, "AUTO")
            self.trace_mutated.emit()
            self.viewport().update()
            return
        if not (mods & Qt.KeyboardModifier.ControlModifier):
            ch = (event.text() or "").upper()
            if ch and len(ch) == 1 and ch in "ACGTRYSWKMBDHVN":
                if self.controller.change_base_call(ch, self.controller.selected_peak):
                    self.step_peak(1)
                return
        super().keyPressEvent(event)


class QtVariantCallerDialog(QDialog):
    """PySide6 Sanger-to-reference Variant Caller dialog with clickable table, alignment view, IUPAC apply, and TSV export."""

    def __init__(
        self,
        chrom: ChromatogramData,
        reference_records: list[SequenceRecord] | None = None,
        on_jump_to_peak: Callable[[int], None] | None = None,
        on_trace_updated: Callable[[], None] | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.chrom = chrom
        self.reference_records = list(reference_records or [])
        self._on_jump_to_peak = on_jump_to_peak
        self._on_trace_updated = on_trace_updated
        self._variants: list[VariantCall] = []

        self.setWindowTitle(f"PyBioEdit (Qt) — Sanger Variant Caller: {chrom.name}")
        self.resize(960, 600)

        root = QVBoxLayout(self)

        # Reference & threshold controls
        ctrl = QHBoxLayout()
        ctrl.addWidget(QLabel("Reference:", self))
        self.ref_cb = QComboBox(self)
        for rec in self.reference_records:
            self.ref_cb.addItem(f"{rec.name} ({len(rec.ungapped_sequence_str)} bp)")
        self.ref_cb.addItem("Custom / Paste Reference...")
        self.ref_cb.currentIndexChanged.connect(self._on_ref_changed)
        ctrl.addWidget(self.ref_cb, stretch=1)

        ctrl.addWidget(QLabel("Min 2nd Peak Ratio:", self))
        self.ratio_sb = QDoubleSpinBox(self)
        self.ratio_sb.setRange(0.10, 0.90)
        self.ratio_sb.setSingleStep(0.05)
        self.ratio_sb.setValue(0.35)
        ctrl.addWidget(self.ratio_sb)

        ctrl.addWidget(QLabel("Min Phred Q:", self))
        self.phred_sb = QSpinBox(self)
        self.phred_sb.setRange(0, 60)
        self.phred_sb.setValue(15)
        ctrl.addWidget(self.phred_sb)

        run_btn = QPushButton("Call Variants", self)
        run_btn.clicked.connect(self.run_variant_calling)
        ctrl.addWidget(run_btn)
        root.addLayout(ctrl)

        self.custom_ref_ed = QLineEdit(self)
        self.custom_ref_ed.setPlaceholderText("Paste reference DNA sequence here if using Custom...")
        self.custom_ref_ed.setVisible(len(self.reference_records) == 0)
        root.addWidget(self.custom_ref_ed)

        splitter = QSplitter(Qt.Orientation.Vertical, self)
        root.addWidget(splitter, stretch=1)

        self.table = QTableWidget(0, 10, splitter)
        self.table.setHorizontalHeaderLabels(
            ["Ref Pos", "Ref", "Trace Pos", "Call", "Type", "HGVS", "Primary", "Secondary", "Ratio", "Q"]
        )
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.itemSelectionChanged.connect(self._on_row_selected)

        self.aln_view = QPlainTextEdit(splitter)
        self.aln_view.setReadOnly(True)
        self.aln_view.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.aln_view.setFont(QFont("Courier New", 10))
        splitter.setSizes([300, 160])

        bar = QHBoxLayout()
        self.status_lbl = QLabel("Select a reference and click 'Call Variants'.", self)
        bar.addWidget(self.status_lbl, stretch=1)

        iupac_btn = QPushButton("Apply IUPAC to Trace", self)
        iupac_btn.clicked.connect(self.apply_iupac_to_trace)
        bar.addWidget(iupac_btn)

        exp_btn = QPushButton("Export TSV...", self)
        exp_btn.clicked.connect(self.export_tsv)
        bar.addWidget(exp_btn)

        close_btn = QPushButton("Close", self)
        close_btn.clicked.connect(self.close)
        bar.addWidget(close_btn)
        root.addLayout(bar)

    def _on_ref_changed(self, idx: int) -> None:
        self.custom_ref_ed.setVisible(idx >= len(self.reference_records))

    def _current_ref_name_and_seq(self) -> tuple[str, str]:
        idx = self.ref_cb.currentIndex()
        if 0 <= idx < len(self.reference_records):
            rec = self.reference_records[idx]
            return rec.name, rec.ungapped_sequence_str
        return "Custom_Reference", self.custom_ref_ed.text().strip()

    def run_variant_calling(self) -> None:
        _ref_name, ref_seq = self._current_ref_name_and_seq()
        if not ref_seq:
            QMessageBox.warning(self, "No Reference", "Select or paste a reference sequence first.")
            return
        aln_ref, aln_qry, variants = call_variants_against_reference(
            self.chrom,
            ref_seq,
            secondary_ratio_threshold=float(self.ratio_sb.value()),
            min_phred=int(self.phred_sb.value()),
        )
        self._variants = variants
        self.table.setRowCount(len(variants))
        for r_idx, v in enumerate(variants):
            vals = [
                str(v.ref_pos),
                v.ref_base,
                str(v.trace_pos) if v.trace_pos is not None else "-",
                v.called_base,
                v.variant_type,
                v.hgvs_like,
                f"{v.primary_channel} ({v.primary_height})",
                f"{v.secondary_channel} ({v.secondary_height})",
                f"{v.secondary_ratio:.2f}",
                str(v.phred_q),
            ]
            for c_idx, val in enumerate(vals):
                self.table.setItem(r_idx, c_idx, QTableWidgetItem(val))
        self.table.resizeColumnsToContents()

        mid = "".join("|" if a == b and a != "-" else " " for a, b in zip(aln_ref, aln_qry))
        self.aln_view.setPlainText(f"Ref: {aln_ref}\n     {mid}\nQry: {aln_qry}")
        self.status_lbl.setText(f"Called {len(variants)} variant(s).")

    def _on_row_selected(self) -> None:
        rows = sorted({idx.row() for idx in self.table.selectedIndexes()})
        if not rows or self._on_jump_to_peak is None:
            return
        v = self._variants[rows[0]]
        if v.trace_idx is not None:
            self._on_jump_to_peak(v.trace_idx)

    def apply_iupac_to_trace(self) -> int:
        applied = 0
        for v in self._variants:
            if v.variant_type == "HET_SNP" and v.trace_idx is not None and 0 <= v.trace_idx < len(self.chrom.bases):
                self.chrom.bases[v.trace_idx] = v.called_base
                self.chrom.edited_indices.add(v.trace_idx)
                applied += 1
        if self._on_trace_updated is not None:
            self._on_trace_updated()
        self.status_lbl.setText(f"Updated {applied} heterozygous peak call(s) on the chromatogram.")
        return applied

    def export_tsv(self) -> None:
        if not self._variants:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Variants TSV", f"{self.chrom.name}_variants.tsv", "TSV (*.tsv)"
        )
        if not path:
            return
        ref_name, _ = self._current_ref_name_and_seq()
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(format_variants_tsv(self._variants, ref_name, self.chrom.name))
        self.status_lbl.setText(f"Exported {len(self._variants)} variant(s) to {path}")


class QtChromatogramWindow(QMainWindow):
    """PySide6 Sanger trace viewer & peak editor with full Tkinter parity."""

    def __init__(
        self,
        chrom: ChromatogramData,
        on_send_to_alignment: Callable[[SequenceRecord], None] | None = None,
        reference_records: list[SequenceRecord] | None = None,
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.preferences = preferences or load_preferences()
        self.controller = TraceController(chrom)
        self._on_send_to_alignment = on_send_to_alignment
        self._reference_records = list(reference_records or [])
        self._icon_actions: list[tuple[str, QAction]] = []
        self._is_dirty: bool = False

        self.canvas = _QtTraceCanvas(self.controller, preferences=self.preferences, parent=self)
        self.setCentralWidget(self.canvas)
        self.canvas.status_changed.connect(self.statusBar().showMessage)
        self.canvas.context_menu_requested.connect(self._show_context_menu)
        self.canvas.trace_mutated.connect(self._on_trace_mutated)

        self._build_toolbar()
        self.setAcceptDrops(True)
        self._update_title()
        self.resize(1040, 500)
        self._refresh_status()

    def _update_title(self) -> None:
        dirty = " *" if self._is_dirty else ""
        self.setWindowTitle(f"PyBioEdit (Qt) — Sanger Trace: {self.controller.chrom.name}{dirty}")

    def _mark_dirty(self) -> None:
        if not self._is_dirty:
            self._is_dirty = True
            self._update_title()

    def _on_trace_mutated(self) -> None:
        self._mark_dirty()
        self._refresh_status()

    def _confirm_discard_changes(self, action_text: str = "Replace the current trace") -> bool:
        """Prompt before discarding unsaved base edits or trims."""
        if not self._is_dirty:
            return True
        resp = QMessageBox.question(
            self,
            "Unsaved Trace Changes",
            f"'{self.controller.chrom.name}' has unsaved base edits or trims.\n"
            f"{action_text} and discard those changes?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No,
        )
        return resp == QMessageBox.StandardButton.Yes

    def closeEvent(self, event) -> None:
        if not self._confirm_discard_changes("Close the Trace Viewer"):
            event.ignore()
            return
        event.accept()

    def _theme_icon(self, key: str):
        return get_qicon(key, theme_name=self.preferences.ui_theme)

    def refresh_icons(self, preferences: UserPreferences | None = None) -> None:
        if preferences is not None:
            self.preferences = preferences
            self.canvas.preferences = preferences
        for key, act in self._icon_actions:
            act.setIcon(self._theme_icon(key))
        self.canvas.viewport().update()

    def _build_toolbar(self) -> None:
        tb = QToolBar("Trace Toolbar", self)
        tb.setIconSize(QSize(18, 18))
        self.addToolBar(tb)

        for key, label, slot in (
            ("file.open", "Open .ab1/.scf...", self.open_trace),
            ("file.save", "Save .scf", self.save_scf),
            ("seq.edit", "Send to Alignment", self.send_to_alignment),
            ("tool.variants", "Call Variants...", self.open_variant_caller),
            (None, "", None),
            ("seq.revcomp", "RevComp Trace", self._revcomp),
            ("edit.cut", "Auto-Trim Q<20", self._auto_trim),
            ("edit.redo", "Reset Trim", self._reset_trim),
            (None, "", None),
            ("seq.features", "Change Base...", self._prompt_change_base),
            ("file.new", "Add Missed Base", self._add_base),
            ("edit.delete", "Delete Base", self._delete_base),
            (None, "", None),
            ("view.zoom_in", "Zoom +", lambda: self._adjust_xzoom(1.25)),
            ("view.zoom_out", "Zoom -", lambda: self._adjust_xzoom(0.8)),
        ):
            if key is None:
                tb.addSeparator()
            else:
                act = QAction(self._theme_icon(key), label, self)
                act.triggered.connect(slot)
                self._icon_actions.append((key, act))
                tb.addAction(act)

        gain_up = QAction("Gain +", self)
        gain_up.setToolTip("Increase vertical fluorescence gain")
        gain_up.triggered.connect(lambda: self._adjust_gain(1.25))
        tb.addAction(gain_up)

        gain_dn = QAction("Gain -", self)
        gain_dn.setToolTip("Decrease vertical fluorescence gain")
        gain_dn.triggered.connect(lambda: self._adjust_gain(0.8))
        tb.addAction(gain_dn)

        tb.addSeparator()
        for base in ("A", "C", "G", "T"):
            chk = QCheckBox(base, tb)
            chk.setChecked(True)
            chk.toggled.connect(lambda checked, b=base: self._toggle_channel(b, checked))
            tb.addWidget(chk)

    def _refresh_status(self) -> None:
        chrom = self.controller.chrom
        trim_r = chrom.trim_right if chrom.trim_right is not None else len(chrom.bases)
        if chrom.bases and 0 <= self.controller.selected_peak < len(chrom.bases):
            idx = self.controller.selected_peak
            b = chrom.bases[idx]
            q = chrom.qualities[idx] if idx < len(chrom.qualities) else 0
            pk = chrom.peak_locs[idx] if idx < len(chrom.peak_locs) else 0
            self.statusBar().showMessage(
                f"Trace: {chrom.name} | Base {idx + 1}/{len(chrom.bases)}: '{b}' "
                f"(Phred Q={q}, Sample={pk}) | Trim: [{chrom.trim_left + 1}..{trim_r}] | "
                f"Type A/C/G/T/IUPAC to edit peak, Insert/Del to add/remove peak"
            )
        else:
            self.statusBar().showMessage(
                f"{chrom.name}: {len(chrom.bases)} bases, {chrom.num_samples} samples"
            )

    def _build_context_menu(self, clicked_sample: int) -> QMenu:
        menu = QMenu(self)
        chrom = self.controller.chrom
        sel = self.controller.selected_peak
        if chrom.bases and 0 <= sel < len(chrom.bases):
            cur_b = chrom.bases[sel]
            menu.addAction(f"Change Base #{sel + 1} ('{cur_b}')...", self._prompt_change_base)
            for b_opt in ("A", "C", "G", "T", "N"):
                menu.addAction(
                    f"Set Base #{sel + 1} to {b_opt}",
                    lambda bb=b_opt, pk=sel: self._set_base_call(bb, pk),
                )
            menu.addSeparator()
        menu.addAction(
            f"Add Base at Sample {clicked_sample} (Auto Peak)",
            lambda sp=clicked_sample: self._add_base_at(sp, "AUTO"),
        )
        menu.addAction(
            f"Add Base 'N' at Sample {clicked_sample}",
            lambda sp=clicked_sample: self._add_base_at(sp, "N"),
        )
        if chrom.bases and 0 <= sel < len(chrom.bases):
            menu.addSeparator()
            menu.addAction(f"Delete Selected Base #{sel + 1}", self._delete_base)
        return menu

    def _show_context_menu(self, global_pos: QPoint, clicked_sample: int) -> None:
        menu = self._build_context_menu(clicked_sample)
        menu.exec(global_pos)

    def _toggle_channel(self, base: str, checked: bool) -> None:
        self.canvas.show_channels[base] = checked
        self.canvas.viewport().update()

    def _adjust_xzoom(self, factor: float) -> None:
        self.canvas.px_per_sample = max(0.5, min(14.0, self.canvas.px_per_sample * factor))
        self.canvas._sync_scrollbars()
        self.canvas.viewport().update()

    def _adjust_gain(self, factor: float) -> None:
        self.canvas.y_gain = max(0.15, min(15.0, self.canvas.y_gain * factor))
        self.canvas.viewport().update()

    def _set_base_call(self, base_ch: str, peak_idx: int) -> None:
        if self.controller.change_base_call(base_ch, peak_idx):
            self._mark_dirty()
            self._refresh_status()
            self.canvas.viewport().update()

    def _add_base_at(self, sample_pos: int, base_ch: str) -> None:
        self.controller.add_base_at_sample(sample_pos, base_ch)
        self._mark_dirty()
        self._refresh_status()
        self.canvas.viewport().update()

    def _revcomp(self) -> None:
        self.controller.reverse_complement()
        self._mark_dirty()
        self._refresh_status()
        self.canvas.viewport().update()

    def _auto_trim(self) -> None:
        self.controller.auto_trim_quality(20)
        self._mark_dirty()
        self._refresh_status()
        self.canvas.viewport().update()

    def _reset_trim(self) -> None:
        self.controller.reset_trim()
        self._mark_dirty()
        self._refresh_status()
        self.canvas.viewport().update()

    def _prompt_change_base(self) -> None:
        val, ok = QInputDialog.getText(self, "Change Base Call", "Enter IUPAC nucleotide (A/C/G/T/N/R/Y/...):")
        if ok and val.strip():
            self._set_base_call(val.strip()[0], self.controller.selected_peak)

    def _add_base(self) -> None:
        self._add_base_at(self.controller.last_clicked_sample, "AUTO")

    def _delete_base(self) -> None:
        if self.controller.delete_selected_peak():
            self._mark_dirty()
            self._refresh_status()
            self.canvas.viewport().update()

    def load_trace_path(self, path: str) -> bool:
        """Load a .ab1/.abi/.scf chromatogram from disk and replace the active trace in place."""
        if not self._confirm_discard_changes():
            return False
        try:
            chrom = load_chromatogram_file(path)
        except Exception as exc:
            QMessageBox.critical(self, "Chromatogram Error", str(exc))
            return False
        self.controller = TraceController(chrom)
        self.canvas.controller = self.controller
        self.canvas._sync_scrollbars()
        self._is_dirty = False
        self._update_title()
        self._refresh_status()
        self.canvas.viewport().update()
        return True

    def open_trace(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open Sanger Chromatogram",
            "",
            "Chromatograms (*.ab1 *.abi *.scf);;All Files (*)",
        )
        if not path:
            return
        self.load_trace_path(path)

    @staticmethod
    def _mime_has_file_uris(md) -> bool:
        """Return True if QMimeData advertises file URLs or Wayland `text/uri-list`."""
        if md is None:
            return False
        if md.hasUrls():
            return True
        if md.hasFormat("text/uri-list") or md.hasFormat("application/x-kde4-urilist"):
            return True
        return False

    @staticmethod
    def _extract_local_paths_from_mime(md) -> list[str]:
        """Extract local file paths from QMimeData, with fallback to raw `text/uri-list` for Wayland."""
        if md is None:
            return []
        paths: list[str] = []
        if md.hasUrls():
            for u in md.urls():
                if u.isLocalFile():
                    p = u.toLocalFile()
                    if p and p not in paths:
                        paths.append(p)
        if not paths and md.hasFormat("text/uri-list"):
            raw = bytes(md.data("text/uri-list")).decode("utf-8", errors="replace")
            for line in raw.splitlines():
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                u = QUrl(s)
                p = u.toLocalFile() if u.isLocalFile() else (s if os.path.isfile(s) else "")
                if p and p not in paths:
                    paths.append(p)
        if not paths and md.hasText():
            for line in (md.text() or "").splitlines():
                s = line.strip()
                if s.startswith("file://"):
                    p = QUrl(s).toLocalFile()
                    if p and p not in paths:
                        paths.append(p)
        return paths

    def dragEnterEvent(self, event) -> None:
        if self._mime_has_file_uris(event.mimeData()):
            event.acceptProposedAction()
            return
        event.ignore()

    def dragMoveEvent(self, event) -> None:
        if self._mime_has_file_uris(event.mimeData()):
            event.acceptProposedAction()
            return
        event.ignore()

    def dropEvent(self, event) -> None:
        paths = self._extract_local_paths_from_mime(event.mimeData())
        if not paths:
            event.ignore()
            return
        self._handle_dropped_paths(paths)
        event.acceptProposedAction()

    def _handle_dropped_paths(self, paths: list[str]) -> bool:
        """Replace the currently open chromatogram with the first dropped .ab1/.abi/.scf file."""
        trace_exts = {".ab1", ".abi", ".scf"}
        trace_paths = [p for p in paths if os.path.isfile(p) and Path(p).suffix.lower() in trace_exts]
        if not trace_paths:
            self.statusBar().showMessage("Drop a .ab1, .abi, or .scf trace file to replace the current chromatogram.")
            return False
        return self.load_trace_path(trace_paths[0])

    def save_scf(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Save Chromatogram (.scf)", f"{self.controller.chrom.name}.scf", "SCF (*.scf)"
        )
        if not path:
            return
        try:
            raw = encode_scf_v3(self.controller.chrom)
            with open(path, "wb") as fh:
                fh.write(raw)
            self._is_dirty = False
            self._update_title()
            self.statusBar().showMessage(f"Saved SCF to {path}")
        except Exception as exc:
            QMessageBox.critical(self, "Save Error", str(exc))

    def send_to_alignment(self) -> None:
        if self._on_send_to_alignment is not None:
            self._on_send_to_alignment(self.controller.to_sequence_record(trimmed=True))
            self.statusBar().showMessage(f"Sent {self.controller.chrom.name} to alignment")

    def jump_to_peak(self, peak_idx: int) -> None:
        locs = self.controller.chrom.peak_locs
        if 0 <= peak_idx < len(locs):
            self.controller.selected_peak = peak_idx
            self.canvas.ensure_peak_visible(peak_idx)
            self._refresh_status()
            self.canvas.viewport().update()

    def open_variant_caller(self) -> None:
        def _on_trace_updated() -> None:
            self._mark_dirty()
            self._refresh_status()
            self.canvas.viewport().update()

        dlg = QtVariantCallerDialog(
            self.controller.chrom,
            reference_records=self._reference_records,
            on_jump_to_peak=self.jump_to_peak,
            on_trace_updated=_on_trace_updated,
            parent=self,
        )
        dlg.show()
        self._vc_dlg = dlg
