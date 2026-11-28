"""PySide6 Plasmid / Feature Map Window with crisp QPainter rendering and SVG export."""

from __future__ import annotations

from typing import Literal

from PySide6.QtCore import QPointF, QRectF, QSize, Qt
from PySide6.QtGui import QAction, QColor, QFont, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFileDialog,
    QMainWindow,
    QMessageBox,
    QToolBar,
    QWidget,
)

from ..io.plasmid_export import (
    _arc_polygon_points,
    _deg_to_xy,
    _linear_box_polygon_points,
    render_plasmid_map_svg,
)
from ..models import (
    SequenceRecord,
    build_circular_map_layout,
    build_linear_map_layout,
    filter_restriction_sites,
)
from ..config.preferences import UserPreferences, load_preferences
from .icons import get_qicon, is_dark_ui_theme


class _QtPlasmidMapCanvas(QWidget):
    """Vector QPainter renderer for CircularMapLayout and LinearMapLayout."""

    def __init__(
        self,
        record: SequenceRecord,
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.record = record
        self.preferences = preferences or load_preferences()
        self.map_mode: Literal["circular", "linear"] = (
            "circular" if record.is_circular else "linear"
        )
        self.cutter_mode: Literal["unique", "dual", "all"] = "unique"
        self.show_enzymes: bool = True

    def paintEvent(self, _event) -> None:
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)
        w, h = float(max(300, self.width())), float(max(240, self.height()))
        ui_theme = self.preferences.resolved_ui_theme()
        is_dark = is_dark_ui_theme(self.preferences.ui_theme)
        painter.fillRect(0, 0, int(w), int(h), QColor(ui_theme["canvas_bg"]))

        backbone_col = QColor("#b0bec5" if is_dark else "#37474f")
        title_col = QColor(ui_theme["name_fg"])
        sub_col = QColor(ui_theme["ruler_fg"])
        tick_col = QColor(ui_theme["ruler_fg"])
        outline_col = QColor("#eceff1" if is_dark else "#212121")
        enz_line_col = QColor("#ce93d8" if is_dark else "#8e24aa")
        enz_text_col = QColor("#ea80fc" if is_dark else "#4a148c")

        sites = (
            filter_restriction_sites(self.record, cutter_mode=self.cutter_mode)
            if self.show_enzymes
            else []
        )

        if self.map_mode == "circular":
            layout = build_circular_map_layout(self.record, width=w, height=h, sites=sites)
            cx, cy, r_bb = layout.center_x, layout.center_y, layout.backbone_radius
            painter.setPen(QPen(backbone_col, 2.2))
            painter.drawEllipse(QPointF(cx, cy), r_bb, r_bb)

            title_font = QFont()
            title_font.setPointSize(12)
            title_font.setBold(True)
            painter.setFont(title_font)
            painter.setPen(title_col)
            painter.drawText(QRectF(cx - 120, cy - 22, 240, 22), Qt.AlignmentFlag.AlignCenter, layout.title)

            sub_font = QFont()
            sub_font.setPointSize(9)
            painter.setFont(sub_font)
            painter.setPen(sub_col)
            painter.drawText(
                QRectF(cx - 120, cy + 2, 240, 20),
                Qt.AlignmentFlag.AlignCenter,
                f"{layout.seq_length} bp ({self.record.topology})",
            )

            tick_font = QFont()
            tick_font.setPointSize(8)
            painter.setFont(tick_font)
            for bp, rx0, ry0, rx1, ry1, deg in layout.ruler_ticks:
                painter.setPen(QPen(tick_col, 1.0))
                painter.drawLine(QPointF(rx0, ry0), QPointF(rx1, ry1))
                tx, ty = _deg_to_xy(cx, cy, r_bb - 16.0, deg)
                painter.drawText(QRectF(tx - 24, ty - 8, 48, 16), Qt.AlignmentFlag.AlignCenter, str(bp))

            feat_font = QFont()
            feat_font.setPointSize(9)
            feat_font.setBold(True)
            for feat in layout.features:
                n_segs = len(feat.segments_deg)
                for s_idx, (s_deg, sw_deg) in enumerate(feat.segments_deg):
                    pts = _arc_polygon_points(
                        cx, cy, feat.inner_radius, feat.outer_radius, s_deg, sw_deg,
                        strand=feat.strand, point_start=(s_idx == 0), point_end=(s_idx == n_segs - 1),
                    )
                    poly = QPolygonF([QPointF(pts[i], pts[i + 1]) for i in range(0, len(pts), 2)])
                    painter.setBrush(QColor(feat.color))
                    painter.setPen(QPen(outline_col, 0.7))
                    painter.drawPolygon(poly)
                painter.setFont(feat_font)
                painter.setPen(QColor(feat.color))
                align = Qt.AlignmentFlag.AlignLeft if feat.label_anchor == "w" else Qt.AlignmentFlag.AlignRight
                rx = feat.label_x if feat.label_anchor == "w" else feat.label_x - 140
                painter.drawText(QRectF(rx, feat.label_y - 9, 140, 18), align | Qt.AlignmentFlag.AlignVCenter, feat.label)

            painter.setFont(tick_font)
            for tk_item in layout.enzyme_ticks:
                painter.setPen(QPen(enz_line_col, 1.0))
                painter.drawLine(QPointF(tk_item.x_inner, tk_item.y_inner), QPointF(tk_item.x_outer, tk_item.y_outer))
                painter.drawLine(QPointF(tk_item.x_outer, tk_item.y_outer), QPointF(tk_item.label_x, tk_item.label_y))
                painter.setPen(enz_text_col)
                align = Qt.AlignmentFlag.AlignLeft if tk_item.label_anchor == "w" else Qt.AlignmentFlag.AlignRight
                rx = tk_item.label_x if tk_item.label_anchor == "w" else tk_item.label_x - 120
                painter.drawText(QRectF(rx, tk_item.label_y - 8, 120, 16), align | Qt.AlignmentFlag.AlignVCenter, tk_item.label)
        else:
            lin = build_linear_map_layout(self.record, width=w, height=h, sites=sites)
            title_font = QFont()
            title_font.setPointSize(12)
            title_font.setBold(True)
            painter.setFont(title_font)
            painter.setPen(title_col)
            painter.drawText(
                QRectF(lin.x_start, 10, w - lin.x_start - 16, 24),
                Qt.AlignmentFlag.AlignLeft,
                f"{lin.title} ({lin.seq_length} bp, {self.record.topology})",
            )
            painter.setPen(QPen(backbone_col, 2.5))
            painter.drawLine(QPointF(lin.x_start, lin.backbone_y), QPointF(lin.x_end, lin.backbone_y))

            tick_font = QFont()
            tick_font.setPointSize(8)
            painter.setFont(tick_font)
            for bp, rx, ry0, ry1 in lin.ruler_ticks:
                painter.setPen(QPen(tick_col, 1.0))
                painter.drawLine(QPointF(rx, ry0), QPointF(rx, ry1))
                painter.drawText(QRectF(rx - 28, ry1 + 2, 56, 16), Qt.AlignmentFlag.AlignCenter, str(bp))

            for box in lin.features:
                n_segs = len(box.segment_boxes)
                for s_idx, (sx0, sx1) in enumerate(box.segment_boxes):
                    pts = _linear_box_polygon_points(
                        sx0, box.y0, sx1, box.y1,
                        strand=box.strand, point_left=(s_idx == 0), point_right=(s_idx == n_segs - 1),
                    )
                    poly = QPolygonF([QPointF(pts[i], pts[i + 1]) for i in range(0, len(pts), 2)])
                    painter.setBrush(QColor(box.color))
                    painter.setPen(QPen(outline_col, 0.7))
                    painter.drawPolygon(poly)
                painter.setPen(QColor(box.color))
                painter.drawText(
                    QRectF((box.x0 + box.x1) / 2.0 - 70, box.y0 - 16, 140, 14),
                    Qt.AlignmentFlag.AlignCenter,
                    box.label,
                )


class QtPlasmidMapWindow(QMainWindow):
    """PySide6 circular & linear plasmid/feature map viewer with SVG export."""

    def __init__(
        self,
        record: SequenceRecord,
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.record = record
        self.preferences = preferences or load_preferences()
        self._icon_actions: list[tuple[str, QAction]] = []
        self.canvas = _QtPlasmidMapCanvas(record, preferences=self.preferences, parent=self)
        self.setCentralWidget(self.canvas)

        self._build_toolbar()
        self.setWindowTitle(f"PyBioEdit (Qt) — Plasmid Map: {record.name}")
        self.resize(920, 660)

    def refresh_icons(self, preferences: UserPreferences | None = None) -> None:
        if preferences is not None:
            self.preferences = preferences
            self.canvas.preferences = preferences
        for key, act in self._icon_actions:
            act.setIcon(get_qicon(key, theme_name=self.preferences.ui_theme))
        self.canvas.update()

    def _build_toolbar(self) -> None:
        tb = QToolBar("Plasmid Map Toolbar", self)
        tb.setIconSize(QSize(18, 18))
        self.addToolBar(tb)

        self.mode_combo = QComboBox(tb)
        self.mode_combo.addItems(["circular", "linear"])
        self.mode_combo.setCurrentText(self.canvas.map_mode)
        self.mode_combo.currentTextChanged.connect(self._on_mode_changed)
        tb.addWidget(self.mode_combo)

        self.cutter_combo = QComboBox(tb)
        self.cutter_combo.addItems(["unique", "dual", "all"])
        self.cutter_combo.currentTextChanged.connect(self._on_cutter_changed)
        tb.addWidget(self.cutter_combo)

        self.enz_chk = QCheckBox("Restriction Sites", tb)
        self.enz_chk.setChecked(True)
        self.enz_chk.toggled.connect(self._on_enz_toggled)
        tb.addWidget(self.enz_chk)

        tb.addSeparator()
        exp_act = QAction(get_qicon("file.export", theme_name=self.preferences.ui_theme), "Export SVG...", self)
        exp_act.triggered.connect(self.export_svg)
        self._icon_actions.append(("file.export", exp_act))
        tb.addAction(exp_act)

    def _on_mode_changed(self, mode: str) -> None:
        self.canvas.map_mode = "circular" if mode == "circular" else "linear"
        self.canvas.update()

    def _on_cutter_changed(self, mode: str) -> None:
        if mode in ("unique", "dual", "all"):
            self.canvas.cutter_mode = mode  # type: ignore[assignment]
            self.canvas.update()

    def _on_enz_toggled(self, checked: bool) -> None:
        self.canvas.show_enzymes = checked
        self.canvas.update()

    def export_svg(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Plasmid Map SVG", f"{self.record.name}_map.svg", "SVG (*.svg)"
        )
        if not path:
            return
        try:
            svg = render_plasmid_map_svg(
                self.record,
                map_mode=self.canvas.map_mode,
                cutter_mode=self.canvas.cutter_mode,
                show_enzymes=self.canvas.show_enzymes,
            )
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(svg)
            self.statusBar().showMessage(f"Exported SVG to {path}")
        except Exception as exc:
            QMessageBox.critical(self, "SVG Export Error", str(exc))
