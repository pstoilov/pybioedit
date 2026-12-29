"""PySide6 Positional Shannon Entropy (Hx) plot dialog."""

from __future__ import annotations

from PySide6.QtCore import QRectF
from PySide6.QtGui import QColor, QPainter, QPen
from PySide6.QtWidgets import QDialog, QLabel, QVBoxLayout, QWidget

from ..config.preferences import UserPreferences, load_preferences
from ..models import SequenceRecord
from ..models.analysis import compute_shannon_entropy


class _EntropyPlotWidget(QWidget):
    def __init__(
        self,
        entropies: list[float],
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.entropies = entropies
        self.preferences = preferences or load_preferences()
        self.setMinimumSize(640, 260)

    def paintEvent(self, _event) -> None:
        painter = QPainter(self)
        try:
            w, h = self.width(), self.height()
            ui_theme = self.preferences.resolved_ui_theme()
            painter.fillRect(0, 0, w, h, QColor(ui_theme["canvas_bg"]))
            if not self.entropies:
                return
            pad_l, pad_r, pad_t, pad_b = 44.0, 16.0, 16.0, 28.0
            plot_w = max(10.0, w - pad_l - pad_r)
            plot_h = max(10.0, h - pad_t - pad_b)
            max_h = max(2.0, max(self.entropies))

            painter.setPen(QPen(QColor(ui_theme["splitter_fg"]), 1))
            painter.drawRect(QRectF(pad_l, pad_t, plot_w, plot_h))

            n = len(self.entropies)
            bar_w = max(1.0, plot_w / max(1, n))
            bar_col = QColor(ui_theme["header_fg"])
            for idx, val in enumerate(self.entropies):
                bh = (val / max_h) * plot_h
                x0 = pad_l + idx * bar_w
                painter.fillRect(QRectF(x0, pad_t + plot_h - bh, max(1.0, bar_w - 0.5), bh), bar_col)
        finally:
            painter.end()


class QtEntropyPlotDialog(QDialog):
    """Simple HiDPI Positional Shannon Entropy (Hx) plot dialog."""

    def __init__(
        self,
        records: list[SequenceRecord],
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.preferences = preferences or load_preferences()
        self.setWindowTitle("Positional Entropy (Hx) Plot")
        self.resize(740, 340)
        entropies = compute_shannon_entropy(records)
        lay = QVBoxLayout(self)
        avg_h = (sum(entropies) / len(entropies)) if entropies else 0.0
        lay.addWidget(
            QLabel(
                f"Columns: {len(entropies)} | Mean Hx: {avg_h:.3f} bits | Max Hx: {max(entropies, default=0.0):.3f} bits",
                self,
            )
        )
        self.plot_widget = _EntropyPlotWidget(entropies, preferences=self.preferences, parent=self)
        lay.addWidget(self.plot_widget, stretch=1)

    def refresh_icons(self, preferences: UserPreferences | None = None) -> None:
        if preferences is not None:
            self.preferences = preferences
            self.plot_widget.preferences = preferences
        self.plot_widget.update()
