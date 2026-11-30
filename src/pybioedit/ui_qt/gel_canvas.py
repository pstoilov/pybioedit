"""Reusable PySide6 Gel Electrophoresis Canvas and Custom Size Standard Manager.

Shared across Restriction Digest, Compare Sequences by Digest, and future PCR,
Southern/Northern blot, and SDS-PAGE protein gel visualizations.
"""

from __future__ import annotations

from PySide6.QtCore import QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QLinearGradient, QMouseEvent, QPainter, QPen
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QMessageBox,
    QPushButton,
    QTextEdit,
    QToolTip,
    QVBoxLayout,
    QWidget,
)

from ..models.gel import (
    BUILTIN_LADDERS,
    GelLadder,
    GelLane,
    GelSimulationConfig,
    get_all_ladders,
    load_custom_ladders,
    save_custom_ladders,
    band_diffusion_scale,
    band_resolution_status,
    simulate_mobility,
)


class QtGelCanvas(QWidget):
    """HiDPI QPainter widget rendering simulated gel electrophoresis lanes and bands."""

    # Emits (lane_index, band_index) when a user clicks a band
    band_selected = Signal(int, int)

    def __init__(
        self,
        lanes: list[GelLane] | None = None,
        config: GelSimulationConfig | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.lanes: list[GelLane] = list(lanes or [])
        self.config: GelSimulationConfig = config or GelSimulationConfig()
        self.selected_band: tuple[int, int] | None = None  # (lane_idx, band_idx)
        self._band_hit_rects: list[tuple[QRectF, int, int, str]] = []
        self.setMouseTracking(True)
        self.setMinimumSize(380, 420)

    def set_data(
        self,
        lanes: list[GelLane],
        config: GelSimulationConfig | None = None,
    ) -> None:
        self.lanes = list(lanes)
        if config is not None:
            self.config = config
        self.selected_band = None
        self.update()

    def set_selected_band(self, lane_idx: int | None, band_idx: int | None) -> None:
        if lane_idx is None or band_idx is None:
            self.selected_band = None
        else:
            self.selected_band = (lane_idx, band_idx)
        self.update()

    def paintEvent(self, _event) -> None:
        painter = QPainter(self)
        try:
            painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
            painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)

            w = float(max(240, self.width()))
            h = float(max(240, self.height()))
            dark = bool(self.config.dark_uv_style)

            bg_col = QColor("#121418" if dark else "#ffffff")
            gel_col = QColor("#1b1f26" if dark else "#f7f9fb")
            border_col = QColor("#37474f" if dark else "#b0bec5")
            text_col = QColor("#eceff1" if dark else "#212121")
            sub_col = QColor("#90a4ae" if dark else "#546e7a")
            well_col = QColor("#090a0d" if dark else "#cfd8dc")
            sel_col = QColor("#ffd740" if dark else "#1976d2")

            painter.fillRect(QRectF(0, 0, w, h), bg_col)

            has_groups = any(lane.group_label for lane in self.lanes)
            left_pad = 72.0
            right_pad = 18.0
            top_pad = 54.0 if has_groups else 38.0
            bot_pad = 24.0

            gel_rect = QRectF(left_pad, top_pad, max(80.0, w - left_pad - right_pad), max(100.0, h - top_pad - bot_pad))
            painter.setBrush(gel_col)
            painter.setPen(QPen(border_col, 1.2))
            painter.drawRoundedRect(gel_rect, 4.0, 4.0)
            painter.setBrush(Qt.BrushStyle.NoBrush)

            self._band_hit_rects = []
            if not self.lanes:
                painter.setPen(sub_col)
                painter.drawText(gel_rect, Qt.AlignmentFlag.AlignCenter, "No lanes to display")
                return

            n_lanes = len(self.lanes)
            lane_w = gel_rect.width() / float(n_lanes)
            well_y = gel_rect.top() + 10.0
            well_h = 8.0
            mig_top = well_y + well_h + 10.0
            mig_h = max(40.0, gel_rect.bottom() - 14.0 - mig_top)

            hdr_font = QFont()
            hdr_font.setPointSize(9)
            hdr_font.setBold(True)
            lbl_font = QFont("Courier New", 8)
            grp_font = QFont()
            grp_font.setPointSize(8)
            grp_font.setBold(True)

            # Optional group brackets above paired/grouped lanes
            if has_groups:
                i = 0
                while i < n_lanes:
                    gl = self.lanes[i].group_label
                    if not gl:
                        i += 1
                        continue
                    j = i
                    while j + 1 < n_lanes and self.lanes[j + 1].group_label == gl:
                        j += 1
                    gx0 = gel_rect.left() + i * lane_w + 6.0
                    gx1 = gel_rect.left() + (j + 1) * lane_w - 6.0
                    painter.setPen(QPen(sub_col, 1.0))
                    painter.drawLine(int(gx0), int(top_pad - 22), int(gx1), int(top_pad - 22))
                    painter.setFont(grp_font)
                    painter.setPen(text_col)
                    painter.drawText(
                        QRectF(gx0, top_pad - 38, max(20.0, gx1 - gx0), 16.0),
                        Qt.AlignmentFlag.AlignCenter,
                        gl,
                    )
                    i = j + 1

            for l_idx, lane in enumerate(self.lanes):
                lx0 = gel_rect.left() + l_idx * lane_w
                xc = lx0 + lane_w / 2.0
                bw = min(56.0, max(20.0, lane_w * 0.62))

                # Lane header
                painter.setFont(hdr_font)
                painter.setPen(text_col)
                short_name = lane.name if len(lane.name) <= 13 else (lane.name[:12] + "…")
                painter.drawText(
                    QRectF(lx0 + 2.0, gel_rect.top() - 20.0, lane_w - 4.0, 18.0),
                    Qt.AlignmentFlag.AlignCenter,
                    short_name,
                )

                # Well
                well_rect = QRectF(xc - bw / 2.0, well_y, bw, well_h)
                painter.setBrush(well_col)
                painter.setPen(QPen(border_col, 0.8))
                painter.drawRoundedRect(well_rect, 1.5, 1.5)
                painter.setBrush(Qt.BrushStyle.NoBrush)

                # Bands
                runoff_count = 0
                for b_idx, band in enumerate(lane.bands):
                    frac = simulate_mobility(
                        band.size,
                        concentration_pct=self.config.concentration_pct,
                        matrix_type=self.config.matrix_type,
                    )
                    if frac > 1.0:
                        if not lane.is_ladder:
                            runoff_count += 1
                        continue
                    by = mig_top + frac * mig_h
                    inten = max(0.10, min(1.0, float(band.intensity)))
                    diff_sc = band_diffusion_scale(band.size, matrix_type=self.config.matrix_type)
                    bh = (3.0 + 3.2 * inten) * diff_sc
                    band_rect = QRectF(xc - bw / 2.0, by - bh / 2.0, bw, bh)

                    # Soft vertical gradient for realistic gel diffusion
                    grad = QLinearGradient(0, band_rect.top(), 0, band_rect.bottom())
                    if dark:
                        base_rgb = (210, 248, 255) if lane.is_ladder else (245, 252, 255)
                    else:
                        base_rgb = (55, 71, 79) if lane.is_ladder else (17, 17, 17)
                    peak_alpha = int(round((0.25 + 0.75 * inten) * 255))
                    edge_alpha = int(round(peak_alpha * 0.18))
                    c_edge = QColor(base_rgb[0], base_rgb[1], base_rgb[2], edge_alpha)
                    c_mid = QColor(base_rgb[0], base_rgb[1], base_rgb[2], peak_alpha)
                    grad.setColorAt(0.0, c_edge)
                    grad.setColorAt(0.5, c_mid)
                    grad.setColorAt(1.0, c_edge)

                    painter.setBrush(grad)
                    painter.setPen(Qt.PenStyle.NoPen)
                    painter.drawRoundedRect(band_rect, 1.4, 1.4)
                    painter.setBrush(Qt.BrushStyle.NoBrush)

                    if self.selected_band == (l_idx, b_idx):
                        painter.setPen(QPen(sel_col, 1.6))
                        painter.drawRoundedRect(band_rect.adjusted(-2.0, -2.0, 2.0, 2.0), 2.0, 2.0)

                    hit_rect = band_rect.adjusted(-4.0, -4.0, 4.0, 4.0)
                    status = band_resolution_status(
                        band.size,
                        concentration_pct=self.config.concentration_pct,
                        matrix_type=self.config.matrix_type,
                    )
                    tip_txt = band.tooltip or band.label
                    if status == "reptation":
                        tip_txt = f"{tip_txt}\nAbove resolution limit (reptation zone)"
                    self._band_hit_rects.append((hit_rect, l_idx, b_idx, tip_txt))

                    # Ladder labels on left rail
                    if lane.is_ladder and l_idx == 0:
                        painter.setFont(lbl_font)
                        painter.setPen(text_col if band.is_reference else sub_col)
                        painter.drawText(
                            QRectF(4.0, by - 7.0, left_pad - 12.0, 14.0),
                            Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                            band.label,
                        )
                    elif self.config.show_band_labels and not lane.is_ladder and band.label:
                        painter.setFont(lbl_font)
                        painter.setPen(sub_col)
                        painter.drawText(
                            QRectF(xc + bw / 2.0 + 3.0, by - 7.0, max(36.0, lane_w * 0.45), 14.0),
                            Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                            band.label,
                        )

                if runoff_count > 0:
                    painter.setFont(lbl_font)
                    painter.setPen(sub_col)
                    painter.drawText(
                        QRectF(lx0 + 2.0, gel_rect.bottom() - 14.0, lane_w - 4.0, 12.0),
                        Qt.AlignmentFlag.AlignCenter,
                        f"({runoff_count} ran off)",
                    )

            # Footer caption
            painter.setFont(lbl_font)
            painter.setPen(sub_col)
            footer = f"{self.config.concentration_pct:.1f}% Agarose | {self.config.detection_method.replace('_', ' ').title()}"
            painter.drawText(
                QRectF(gel_rect.left(), gel_rect.bottom() + 4.0, gel_rect.width(), 16.0),
                Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                footer,
            )
        finally:
            painter.end()

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        pos = event.position()
        for rect, _li, _bi, tip in reversed(self._band_hit_rects):
            if rect.contains(pos):
                QToolTip.showText(event.globalPosition().toPoint(), tip, self)
                return
        QToolTip.hideText()

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            pos = event.position()
            for rect, li, bi, _tip in reversed(self._band_hit_rects):
                if rect.contains(pos):
                    self.selected_band = (li, bi)
                    self.band_selected.emit(li, bi)
                    self.update()
                    return
        super().mousePressEvent(event)


class QtCustomLadderDialog(QDialog):
    """Dialog for inspecting built-in size standards and creating/editing custom gel ladders."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Manage Gel Size Standards (Ladders)")
        self.resize(620, 420)
        self._custom: dict[str, GelLadder] = load_custom_ladders()
        self._all: dict[str, GelLadder] = get_all_ladders()

        root = QVBoxLayout(self)
        body = QHBoxLayout()

        # Left list of ladders
        left_lay = QVBoxLayout()
        left_lay.addWidget(QLabel("Available Ladders:", self))
        self.ladder_list = QListWidget(self)
        self.ladder_list.currentTextChanged.connect(self._on_ladder_selected)
        left_lay.addWidget(self.ladder_list, stretch=1)

        lbtn_row = QHBoxLayout()
        new_btn = QPushButton("+ New", self)
        new_btn.clicked.connect(self._new_ladder)
        lbtn_row.addWidget(new_btn)

        del_btn = QPushButton("Delete", self)
        del_btn.clicked.connect(self._delete_ladder)
        lbtn_row.addWidget(del_btn)
        left_lay.addLayout(lbtn_row)
        body.addLayout(left_lay, stretch=2)

        # Right editor form
        right_lay = QVBoxLayout()
        form = QFormLayout()
        self.name_ed = QLineEdit(self)
        form.addRow("Ladder Name:", self.name_ed)

        self.unit_cb = QComboBox(self)
        self.unit_cb.addItems(["bp", "nt", "kDa"])
        form.addRow("Unit:", self.unit_cb)
        right_lay.addLayout(form)

        right_lay.addWidget(
            QLabel("Band sizes (one per line or comma-separated; add '*' for bright reference band):", self)
        )
        self.sizes_ed = QTextEdit(self)
        self.sizes_ed.setPlaceholderText("10000\n5000\n3000*\n1000*\n500")
        right_lay.addWidget(self.sizes_ed, stretch=1)

        save_btn = QPushButton("Save Custom Ladder", self)
        save_btn.clicked.connect(self._save_current)
        right_lay.addWidget(save_btn)
        body.addLayout(right_lay, stretch=3)

        root.addLayout(body, stretch=1)

        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Close, self)
        btns.rejected.connect(self.accept)
        root.addWidget(btns)

        self._refresh_list()

    def _refresh_list(self, select_name: str | None = None) -> None:
        self._all = dict(BUILTIN_LADDERS)
        self._all.update(self._custom)
        self.ladder_list.clear()
        for name in self._all:
            self.ladder_list.addItem(name)
        if select_name and select_name in self._all:
            items = self.ladder_list.findItems(select_name, Qt.MatchFlag.MatchExactly)
            if items:
                self.ladder_list.setCurrentItem(items[0])
        elif self.ladder_list.count() > 0:
            self.ladder_list.setCurrentRow(0)

    def _on_ladder_selected(self, name: str) -> None:
        lad = self._all.get(name)
        if lad is None:
            return
        self.name_ed.setText(lad.name)
        self.unit_cb.setCurrentText(lad.unit)
        ref_set = set(lad.reference_sizes)
        lines = [f"{sz}*" if sz in ref_set else str(sz) for sz in lad.sizes]
        self.sizes_ed.setPlainText("\n".join(lines))

    def _new_ladder(self) -> None:
        self.name_ed.setText("Custom Ladder")
        self.unit_cb.setCurrentText("bp")
        self.sizes_ed.setPlainText("10000\n5000\n3000*\n1000*\n500\n200")
        self.name_ed.setFocus()
        self.name_ed.selectAll()

    def _delete_ladder(self) -> None:
        cur = self.ladder_list.currentItem()
        if cur is None:
            return
        name = cur.text()
        if name in BUILTIN_LADDERS and name not in self._custom:
            QMessageBox.information(self, "Built-in Ladder", f"'{name}' is a built-in ladder and cannot be deleted.")
            return
        self._custom.pop(name, None)
        save_custom_ladders(self._custom)
        self._refresh_list()

    def _save_current(self) -> None:
        name = self.name_ed.text().strip()
        if not name:
            QMessageBox.warning(self, "Invalid Name", "Enter a name for the custom ladder.")
            return
        if name in BUILTIN_LADDERS:
            QMessageBox.warning(self, "Reserved Name", f"'{name}' is a built-in ladder name. Choose a different name.")
            return

        raw_tokens = self.sizes_ed.toPlainText().replace(",", "\n").splitlines()
        sizes: set[int] = set()
        refs: set[int] = set()
        for tok in raw_tokens:
            s = tok.strip()
            if not s:
                continue
            is_ref = s.endswith("*")
            num_s = s.rstrip("*").strip()
            try:
                val = int(float(num_s))
            except ValueError:
                QMessageBox.warning(self, "Invalid Band Size", f"Could not parse band size: '{tok}'")
                return
            if val > 0:
                sizes.add(val)
                if is_ref:
                    refs.add(val)

        if not sizes:
            QMessageBox.warning(self, "No Bands", "Enter at least one positive band size.")
            return

        self._custom[name] = GelLadder(
            name=name,
            sizes=tuple(sorted(sizes, reverse=True)),
            reference_sizes=tuple(sorted(refs, reverse=True)),
            unit=self.unit_cb.currentText(),
            matrix_type="agarose_dna",
            builtin=False,
        )
        save_custom_ladders(self._custom)
        self._refresh_list(select_name=name)
