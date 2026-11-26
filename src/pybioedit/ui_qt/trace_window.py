"""PySide6 Sanger Chromatogram Trace & Peak Editor backed by TraceController."""

from __future__ import annotations

from typing import Callable

from PySide6.QtCore import QPointF, QRectF, QSize, Qt, Signal
from PySide6.QtGui import QAction, QColor, QFont, QMouseEvent, QPainter, QPainterPath, QPen
from PySide6.QtWidgets import (
    QAbstractScrollArea,
    QCheckBox,
    QFileDialog,
    QInputDialog,
    QMainWindow,
    QMessageBox,
    QToolBar,
)

from ..constants import TRACE_COLORS
from ..controllers import TraceController
from ..io.trace_io import encode_scf_v3
from ..models import ChromatogramData, SequenceRecord
from .icons import get_qicon


class _QtTraceCanvas(QAbstractScrollArea):
    """HiDPI QPainter Sanger chromatogram trace and base-call editor."""

    status_changed = Signal(str)

    def __init__(self, controller: TraceController, parent=None):
        super().__init__(parent)
        self.controller = controller
        self.px_per_sample = 2.5
        self.y_gain = 1.0
        self.show_channels = {"A": True, "C": True, "G": True, "T": True}
        self._sync_scrollbars()

    def _sync_scrollbars(self) -> None:
        n_samp = max(1, self.controller.chrom.num_samples)
        vis_samp = max(1, int(self.viewport().width() / max(0.2, self.px_per_sample)))
        hbar = self.horizontalScrollBar()
        hbar.setRange(0, max(0, n_samp - vis_samp))
        hbar.setPageStep(vis_samp)

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._sync_scrollbars()

    def paintEvent(self, _event) -> None:
        painter = QPainter(self.viewport())
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        vw, vh = self.viewport().width(), self.viewport().height()
        painter.fillRect(0, 0, vw, vh, QColor("#ffffff"))

        chrom = self.controller.chrom
        n_samp = chrom.num_samples
        if n_samp <= 0:
            return

        start_s = self.horizontalScrollBar().value()
        end_s = min(n_samp, start_s + int(vw / max(0.2, self.px_per_sample)) + 4)

        trace_top = 80.0
        trace_bot = max(trace_top + 40.0, float(vh - 20))
        trace_h = trace_bot - trace_top

        max_val = max(
            (max(arr) for arr in chrom.traces.values() if arr),
            default=100,
        )
        max_val = max(1, max_val)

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
                norm = min(1.2, (arr[s] / float(max_val)) * self.y_gain)
                y = trace_bot - norm * trace_h * 0.85
                if not started:
                    path.moveTo(QPointF(x, y))
                    started = True
                else:
                    path.lineTo(QPointF(x, y))
            painter.setPen(QPen(QColor(TRACE_COLORS.get(base, "#424242")), 1.5))
            painter.drawPath(path)

        # Draw base calls & quality bars
        base_font = QFont("Courier New", 11, QFont.Weight.Bold)
        pos_font = QFont()
        pos_font.setPointSize(8)

        for idx, b_ch in enumerate(chrom.bases):
            if idx >= len(chrom.peak_locs):
                break
            pk = chrom.peak_locs[idx]
            if pk < start_s or pk > end_s:
                continue
            x = (pk - start_s) * self.px_per_sample
            is_sel = idx == self.controller.selected_peak
            if is_sel:
                painter.fillRect(QRectF(x - 8, 22, 16, vh - 30), QColor(227, 242, 253, 120))

            if (idx + 1) == 1 or (idx + 1) % 10 == 0:
                painter.setFont(pos_font)
                painter.setPen(QColor("#455a64"))
                painter.drawText(QRectF(x - 16, 4, 32, 16), Qt.AlignmentFlag.AlignCenter, str(idx + 1))

            painter.setFont(base_font)
            is_trimmed = idx < chrom.trim_left or (chrom.trim_right is not None and idx >= chrom.trim_right)
            col = "#9e9e9e" if is_trimmed else TRACE_COLORS.get(b_ch.upper(), "#212121")
            painter.setPen(QColor(col))
            painter.drawText(QRectF(x - 10, 44, 20, 22), Qt.AlignmentFlag.AlignCenter, b_ch)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        sample = self.horizontalScrollBar().value() + int(event.position().x() / max(0.2, self.px_per_sample))
        self.controller.last_clicked_sample = max(0, sample)
        locs = self.controller.chrom.peak_locs
        if locs:
            nearest = min(range(len(locs)), key=lambda i: abs(locs[i] - sample))
            self.controller.selected_peak = nearest
            base = self.controller.chrom.bases[nearest] if nearest < len(self.controller.chrom.bases) else "?"
            self.status_changed.emit(f"Peak #{nearest + 1}: {base} (sample {locs[nearest]})")
        self.viewport().update()


class QtChromatogramWindow(QMainWindow):
    """PySide6 Sanger trace viewer & peak editor."""

    def __init__(
        self,
        chrom: ChromatogramData,
        on_send_to_alignment: Callable[[SequenceRecord], None] | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.controller = TraceController(chrom)
        self._on_send_to_alignment = on_send_to_alignment
        self.canvas = _QtTraceCanvas(self.controller, parent=self)
        self.setCentralWidget(self.canvas)
        self.canvas.status_changed.connect(self.statusBar().showMessage)

        self._build_toolbar()
        self.setWindowTitle(f"PyBioEdit (Qt) — Sanger Trace: {chrom.name}")
        self.resize(1120, 520)
        self.statusBar().showMessage(f"{chrom.name}: {len(chrom.bases)} base calls, {chrom.num_samples} samples")

    def _build_toolbar(self) -> None:
        tb = QToolBar("Trace Toolbar", self)
        tb.setIconSize(QSize(18, 18))
        self.addToolBar(tb)

        for key, label, slot in (
            ("file.save", "Save .scf", self.save_scf),
            ("seq.edit", "Send to Alignment", self.send_to_alignment),
            (None, "", None),
            ("edit.undo", "RevComp Trace", self._revcomp),
            ("edit.cut", "Auto-Trim Q<20", self._auto_trim),
            ("edit.redo", "Reset Trim", self._reset_trim),
            (None, "", None),
            ("edit.paste", "Change Base...", self._prompt_change_base),
            ("file.new", "Add Missed Base", self._add_base),
            ("edit.delete", "Delete Base", self._delete_base),
            (None, "", None),
            ("view.zoom_in", "Zoom X +", lambda: self._adjust_xzoom(1.25)),
            ("view.zoom_out", "Zoom X -", lambda: self._adjust_xzoom(0.8)),
        ):
            if key is None:
                tb.addSeparator()
            else:
                act = QAction(get_qicon(key), label, self)
                act.triggered.connect(slot)
                tb.addAction(act)

        tb.addSeparator()
        for base in ("A", "C", "G", "T"):
            chk = QCheckBox(base, tb)
            chk.setChecked(True)
            chk.toggled.connect(lambda checked, b=base: self._toggle_channel(b, checked))
            tb.addWidget(chk)

    def _toggle_channel(self, base: str, checked: bool) -> None:
        self.canvas.show_channels[base] = checked
        self.canvas.viewport().update()

    def _adjust_xzoom(self, factor: float) -> None:
        self.canvas.px_per_sample = max(0.4, min(12.0, self.canvas.px_per_sample * factor))
        self.canvas._sync_scrollbars()
        self.canvas.viewport().update()

    def _revcomp(self) -> None:
        self.controller.reverse_complement()
        self.canvas.viewport().update()

    def _auto_trim(self) -> None:
        self.controller.auto_trim_quality(min_q=20)
        self.canvas.viewport().update()

    def _reset_trim(self) -> None:
        self.controller.reset_trim()
        self.canvas.viewport().update()

    def _prompt_change_base(self) -> None:
        val, ok = QInputDialog.getText(self, "Change Base Call", "New IUPAC base (A/C/G/T/N/R/Y/...):")
        if ok and val and self.controller.change_base_call(val):
            self.canvas.viewport().update()

    def _add_base(self) -> None:
        self.controller.add_base_at_sample(self.controller.last_clicked_sample, "AUTO")
        self.canvas.viewport().update()

    def _delete_base(self) -> None:
        if self.controller.delete_selected_peak():
            self.canvas.viewport().update()

    def save_scf(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Save Chromatogram (.scf)", f"{self.controller.chrom.name}.scf", "SCF (*.scf)"
        )
        if not path:
            return
        try:
            data = encode_scf_v3(self.controller.chrom)
            with open(path, "wb") as fh:
                fh.write(data)
            self.statusBar().showMessage(f"Saved SCF to {path}")
        except Exception as exc:
            QMessageBox.critical(self, "Save SCF Error", str(exc))

    def send_to_alignment(self) -> None:
        if self._on_send_to_alignment is not None:
            self._on_send_to_alignment(self.controller.to_sequence_record(trimmed=True))
            self.statusBar().showMessage(f"Sent {self.controller.chrom.name} to alignment")
