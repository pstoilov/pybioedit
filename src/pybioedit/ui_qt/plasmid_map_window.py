"""PySide6 Plasmid / Feature Map Window with non-overlapping labels, feature/enzyme tables, and SVG export."""

from __future__ import annotations

from typing import Literal

from PySide6.QtCore import QPointF, QRectF, QSize, Qt
from PySide6.QtGui import QAction, QColor, QFont, QPainter, QPen, QPolygonF, QWheelEvent
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QTextEdit,
    QToolBar,
    QVBoxLayout,
    QWidget,
)

from ..config.preferences import UserPreferences, load_preferences
from ..io.plasmid_export import (
    _arc_polygon_points,
    _deg_to_xy,
    _linear_box_polygon_points,
    render_plasmid_map_svg,
)
from ..models import (
    EnzymeScanResult,
    RestrictionSite,
    SequenceRecord,
    build_circular_map_layout,
    build_linear_map_layout,
    filter_enzymes_by_category,
    scan_restriction_enzymes,
)
from .enzyme_selector import QtEnzymeSelectorDialog
from .icons import get_qicon, is_dark_ui_theme


class QtMapFeatureSelectionDialog(QDialog):
    """Per-feature visibility dialog allowing independent selection for Map vs. Feature Table."""

    def __init__(
        self,
        record: SequenceRecord,
        map_visible: set[int],
        table_visible: set[int],
        parent=None,
    ):
        super().__init__(parent)
        self.record = record
        self._map_vis: set[int] = set(map_visible)
        self._table_vis: set[int] = set(table_visible)

        self.setWindowTitle(f"Select Features — {record.name}")
        self.resize(680, 460)

        root = QVBoxLayout(self)

        # Category filter & bulk controls
        top = QHBoxLayout()
        top.addWidget(QLabel("Category:", self))
        self.cat_cb = QComboBox(self)
        cats = sorted({a.category or "Other" for a in record.annotations})
        self.cat_cb.addItem("All Categories")
        for c in cats:
            self.cat_cb.addItem(c)
        self.cat_cb.currentTextChanged.connect(self._populate_table)
        top.addWidget(self.cat_cb, stretch=1)

        for lbl, slot in (
            ("Map: All", lambda: self._set_column(True, True)),
            ("Map: None", lambda: self._set_column(True, False)),
            ("Table: All", lambda: self._set_column(False, True)),
            ("Table: None", lambda: self._set_column(False, False)),
            ("Table <- Map", self._sync_table_from_map),
        ):
            btn = QPushButton(lbl, self)
            btn.clicked.connect(slot)
            top.addWidget(btn)
        root.addLayout(top)

        self.table = QTableWidget(0, 5, self)
        self.table.setHorizontalHeaderLabels(
            ["Feature", "Category", "Coordinates", "On Map", "In Table"]
        )
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.itemChanged.connect(self._on_item_changed)
        root.addWidget(self.table, stretch=1)

        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
            self,
        )
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        root.addWidget(btns)

        self._row_ann_indices: list[int] = []
        self._populating = False
        self._populate_table()

    def _populate_table(self) -> None:
        self._populating = True
        try:
            cat_filter = self.cat_cb.currentText()
            seq_len = max(1, self.record.ungapped_length)
            rows = []
            for idx, ann in enumerate(self.record.annotations):
                cat = ann.category or "Other"
                if cat_filter != "All Categories" and cat != cat_filter:
                    continue
                segs = ann.resolved_segments(seq_len)
                coord = (
                    ", ".join(f"{s}..{e}" for s, e in segs)
                    if segs
                    else f"{ann.start}..{ann.end}"
                )
                rows.append((idx, ann.label or ann.name, cat, coord))

            self._row_ann_indices = [r[0] for r in rows]
            self.table.setRowCount(len(rows))
            for r_i, (ann_idx, lbl, cat, coord) in enumerate(rows):
                self.table.setItem(r_i, 0, QTableWidgetItem(lbl))
                self.table.setItem(r_i, 1, QTableWidgetItem(cat))
                self.table.setItem(r_i, 2, QTableWidgetItem(coord))

                map_item = QTableWidgetItem("")
                map_item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
                map_item.setCheckState(
                    Qt.CheckState.Checked if ann_idx in self._map_vis else Qt.CheckState.Unchecked
                )
                self.table.setItem(r_i, 3, map_item)

                tbl_item = QTableWidgetItem("")
                tbl_item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
                tbl_item.setCheckState(
                    Qt.CheckState.Checked if ann_idx in self._table_vis else Qt.CheckState.Unchecked
                )
                self.table.setItem(r_i, 4, tbl_item)
            self.table.resizeColumnsToContents()
        finally:
            self._populating = False

    def _on_item_changed(self, item: QTableWidgetItem) -> None:
        if self._populating:
            return
        r = item.row()
        c = item.column()
        if not (0 <= r < len(self._row_ann_indices)) or c not in (3, 4):
            return
        ann_idx = self._row_ann_indices[r]
        checked = item.checkState() == Qt.CheckState.Checked
        target = self._map_vis if c == 3 else self._table_vis
        if checked:
            target.add(ann_idx)
        else:
            target.discard(ann_idx)

    def _set_column(self, is_map: bool, checked: bool) -> None:
        target = self._map_vis if is_map else self._table_vis
        for ann_idx in self._row_ann_indices:
            if checked:
                target.add(ann_idx)
            else:
                target.discard(ann_idx)
        self._populate_table()

    def _sync_table_from_map(self) -> None:
        self._table_vis = set(self._map_vis)
        self._populate_table()

    @property
    def map_visible_indices(self) -> set[int]:
        return set(self._map_vis)

    @property
    def table_visible_indices(self) -> set[int]:
        return set(self._table_vis)


class _QtPlasmidMapCanvas(QWidget):
    """Vector QPainter renderer for CircularMapLayout and LinearMapLayout with non-overlapping labels."""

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
        self.show_enzymes: bool = True
        self.visible_feature_indices: set[int] | None = None
        self.sites: list[RestrictionSite] = []
        self.highlighted_ann_index: int | None = None
        self.zoom_factor: float = 1.0
        self._base_w: int = 920
        self._base_h: int = 560
        self.setMinimumSize(self._base_w, self._base_h)

    def set_zoom(self, factor: float) -> None:
        self.zoom_factor = max(0.5, min(4.0, round(float(factor), 2)))
        new_w = max(480, int(round(self._base_w * self.zoom_factor)))
        new_h = max(320, int(round(self._base_h * self.zoom_factor)))
        self.setMinimumSize(new_w, new_h)
        self.resize(new_w, new_h)
        self.update()

    def wheelEvent(self, event: QWheelEvent) -> None:
        if event.modifiers() & Qt.KeyboardModifier.ControlModifier:
            delta = event.angleDelta().y()
            if delta:
                self.set_zoom(self.zoom_factor + (0.2 if delta > 0 else -0.2))
                event.accept()
                return
        super().wheelEvent(event)

    def paintEvent(self, _event) -> None:
        painter = QPainter(self)
        try:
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
            hi_outline_col = QColor("#ffd740" if is_dark else "#ff6f00")
            enz_line_col = QColor("#ce93d8" if is_dark else "#8e24aa")
            enz_text_col = QColor("#ea80fc" if is_dark else "#4a148c")

            active_sites = self.sites if self.show_enzymes else []

            if self.map_mode == "circular":
                layout = build_circular_map_layout(
                    self.record,
                    width=w,
                    height=h,
                    sites=active_sites,
                    visible_feature_indices=self.visible_feature_indices,
                )
                cx, cy, r_bb = layout.center_x, layout.center_y, layout.backbone_radius
                painter.setPen(QPen(backbone_col, 2.2))
                painter.drawEllipse(QPointF(cx, cy), r_bb, r_bb)

                title_font = QFont()
                title_font.setPointSize(12)
                title_font.setBold(True)
                painter.setFont(title_font)
                painter.setPen(title_col)
                painter.drawText(
                    QRectF(cx - 120, cy - 22, 240, 22),
                    Qt.AlignmentFlag.AlignCenter,
                    layout.title,
                )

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
                    painter.drawText(
                        QRectF(tx - 24, ty - 8, 48, 16),
                        Qt.AlignmentFlag.AlignCenter,
                        str(bp),
                    )

                feat_font = QFont()
                feat_font.setPointSize(9)
                feat_font.setBold(True)
                for feat in layout.features:
                    is_hi = feat.ann_index == self.highlighted_ann_index
                    n_segs = len(feat.segments_deg)
                    for s_idx, (s_deg, sw_deg) in enumerate(feat.segments_deg):
                        pts = _arc_polygon_points(
                            cx,
                            cy,
                            feat.inner_radius,
                            feat.outer_radius,
                            s_deg,
                            sw_deg,
                            strand=feat.strand,
                            point_start=(s_idx == 0),
                            point_end=(s_idx == n_segs - 1),
                        )
                        poly = QPolygonF([QPointF(pts[i], pts[i + 1]) for i in range(0, len(pts), 2)])
                        painter.setBrush(QColor(feat.color))
                        painter.setPen(
                            QPen(hi_outline_col, 2.2) if is_hi else QPen(outline_col, 0.7)
                        )
                        painter.drawPolygon(poly)

                    # 2-segment bent leader line from feature arc to non-overlapping rail label
                    painter.setBrush(Qt.BrushStyle.NoBrush)
                    painter.setPen(QPen(QColor(feat.color), 1.4 if is_hi else 0.9))
                    painter.drawLine(
                        QPointF(feat.leader_x0, feat.leader_y0),
                        QPointF(feat.leader_elbow_x, feat.leader_elbow_y),
                    )
                    painter.drawLine(
                        QPointF(feat.leader_elbow_x, feat.leader_elbow_y),
                        QPointF(feat.label_x, feat.label_y),
                    )
                    painter.setFont(feat_font)
                    painter.setPen(QColor(feat.color))
                    align = (
                        Qt.AlignmentFlag.AlignLeft
                        if feat.label_anchor == "w"
                        else Qt.AlignmentFlag.AlignRight
                    )
                    rx = (feat.label_x + 3.0) if feat.label_anchor == "w" else (feat.label_x - 143.0)
                    painter.drawText(
                        QRectF(rx, feat.label_y - 8, 140, 16),
                        align | Qt.AlignmentFlag.AlignVCenter,
                        feat.label,
                    )

                painter.setFont(tick_font)
                for tk_item in layout.enzyme_ticks:
                    painter.setPen(QPen(enz_line_col, 1.0, Qt.PenStyle.DashLine))
                    painter.drawLine(
                        QPointF(tk_item.x_inner, tk_item.y_inner),
                        QPointF(tk_item.x_outer, tk_item.y_outer),
                    )
                    painter.setPen(QPen(enz_line_col, 0.9))
                    painter.drawLine(
                        QPointF(tk_item.x_outer, tk_item.y_outer),
                        QPointF(tk_item.label_x, tk_item.label_y),
                    )
                    painter.setPen(enz_text_col)
                    align = (
                        Qt.AlignmentFlag.AlignLeft
                        if tk_item.label_anchor == "w"
                        else Qt.AlignmentFlag.AlignRight
                    )
                    rx = (tk_item.label_x + 3.0) if tk_item.label_anchor == "w" else (tk_item.label_x - 123.0)
                    painter.drawText(
                        QRectF(rx, tk_item.label_y - 8, 120, 16),
                        align | Qt.AlignmentFlag.AlignVCenter,
                        tk_item.label,
                    )
            else:
                lin = build_linear_map_layout(
                    self.record,
                    width=w,
                    height=h,
                    sites=active_sites,
                    visible_feature_indices=self.visible_feature_indices,
                )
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
                painter.drawLine(
                    QPointF(lin.x_start, lin.backbone_y),
                    QPointF(lin.x_end, lin.backbone_y),
                )

                tick_font = QFont()
                tick_font.setPointSize(8)
                painter.setFont(tick_font)
                for bp, rx, ry0, ry1 in lin.ruler_ticks:
                    painter.setPen(QPen(tick_col, 1.0))
                    painter.drawLine(QPointF(rx, ry0), QPointF(rx, ry1))
                    painter.drawText(
                        QRectF(rx - 28, ry1 + 2, 56, 16),
                        Qt.AlignmentFlag.AlignCenter,
                        str(bp),
                    )

                feat_font = QFont()
                feat_font.setPointSize(9)
                feat_font.setBold(True)
                for box in lin.features:
                    is_hi = box.ann_index == self.highlighted_ann_index
                    n_segs = len(box.segment_boxes)
                    if n_segs > 1:
                        mid_y = (box.y0 + box.y1) / 2.0
                        painter.setPen(QPen(QColor(box.color), 1.5, Qt.PenStyle.DashLine))
                        painter.drawLine(QPointF(box.x0, mid_y), QPointF(box.x1, mid_y))
                    for s_idx, (sx0, sx1) in enumerate(box.segment_boxes):
                        pts = _linear_box_polygon_points(
                            sx0,
                            box.y0,
                            sx1,
                            box.y1,
                            strand=box.strand,
                            point_left=(s_idx == 0),
                            point_right=(s_idx == n_segs - 1),
                        )
                        poly = QPolygonF([QPointF(pts[i], pts[i + 1]) for i in range(0, len(pts), 2)])
                        painter.setBrush(QColor(box.color))
                        painter.setPen(
                            QPen(hi_outline_col, 2.2) if is_hi else QPen(outline_col, 0.7)
                        )
                        painter.drawPolygon(poly)

                    lx = box.label_x if box.label_x else (box.x0 + box.x1) / 2.0
                    ly = box.label_y if box.label_y else (box.y0 - 4.0)
                    painter.setBrush(Qt.BrushStyle.NoBrush)
                    if box.strand != "-" and ly < box.y0 - 8.0:
                        painter.setPen(QPen(QColor(box.color), 0.7, Qt.PenStyle.DashLine))
                        painter.drawLine(QPointF(lx, box.y0), QPointF(lx, ly + 2.0))
                    elif box.strand == "-" and ly > box.y1 + 14.0:
                        painter.setPen(QPen(QColor(box.color), 0.7, Qt.PenStyle.DashLine))
                        painter.drawLine(QPointF(lx, box.y1), QPointF(lx, ly - 10.0))
                    painter.setFont(feat_font)
                    painter.setPen(QColor(box.color))
                    painter.drawText(
                        QRectF(lx - 75.0, ly - 12.0, 150.0, 14.0),
                        Qt.AlignmentFlag.AlignCenter,
                        box.label,
                    )

                painter.setFont(tick_font)
                for tk_item in lin.enzyme_ticks:
                    painter.setPen(QPen(enz_line_col, 1.0, Qt.PenStyle.DashLine))
                    painter.drawLine(
                        QPointF(tk_item.x_inner, tk_item.y_inner),
                        QPointF(tk_item.x_outer, tk_item.y_outer),
                    )
                    painter.setPen(enz_text_col)
                    painter.drawText(
                        QRectF(tk_item.label_x - 60.0, tk_item.label_y - 12.0, 120.0, 14.0),
                        Qt.AlignmentFlag.AlignCenter,
                        tk_item.label,
                    )
        finally:
            painter.end()


class QtPlasmidMapWindow(QMainWindow):
    """PySide6 circular & linear plasmid/feature map viewer with feature/enzyme selectors, table, and SVG export."""

    def __init__(
        self,
        record: SequenceRecord,
        preferences: UserPreferences | None = None,
        owner_window=None,
        parent=None,
    ):
        super().__init__(parent)
        self.record = record
        self.preferences = preferences or load_preferences()
        self._owner_window = owner_window if owner_window is not None else parent
        self._child_windows: list[QMainWindow] = []
        self._icon_actions: list[tuple[str, QAction]] = []

        # Per-feature visibility (independent sets for map vs. table)
        all_feat_idx = set(range(len(record.annotations)))
        self.map_visible_features: set[int] = set(all_feat_idx)
        self.table_visible_features: set[int] = set(all_feat_idx)

        # Restriction enzyme scan & default selection (deduplicated unique cutters)
        self._deduplicate_isoschizomers: bool = True
        self._enzyme_scan: EnzymeScanResult = scan_restriction_enzymes(
            record, deduplicate_isoschizomers=self._deduplicate_isoschizomers
        )
        self.selected_enzymes: set[str] = set(
            filter_enzymes_by_category(self._enzyme_scan, "unique")
        )
        self.map_visible_enzymes: set[str] = set(self.selected_enzymes)
        self._populating_enz_table: bool = False

        # Main vertical splitter: map canvas on top, feature/enzyme table panel below
        self.splitter = QSplitter(Qt.Orientation.Vertical, self)
        self.setCentralWidget(self.splitter)

        self.map_scroll = QScrollArea(self.splitter)
        self.map_scroll.setWidgetResizable(False)
        self.canvas = _QtPlasmidMapCanvas(record, preferences=self.preferences, parent=self.map_scroll)
        self.map_scroll.setWidget(self.canvas)
        self.splitter.addWidget(self.map_scroll)

        self.bottom_tabs = QTabWidget(self.splitter)
        self._build_bottom_tables()
        self.splitter.addWidget(self.bottom_tabs)
        self.splitter.setSizes([520, 220])

        self._build_toolbar()
        self._apply_selections()
        self.setWindowTitle(f"PyBioEdit (Qt) — Plasmid Map: {record.name}")
        self.resize(1020, 760)

    def _build_bottom_tables(self) -> None:
        # Tab 1: Features Table
        self.feat_table = QTableWidget(0, 5, self.bottom_tabs)
        self.feat_table.setHorizontalHeaderLabels(
            ["Feature", "Category", "Strand", "Coordinates", "Length (bp)"]
        )
        self.feat_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.feat_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.feat_table.itemSelectionChanged.connect(self._on_feature_row_selected)
        self._table_row_ann_indices: list[int] = []
        self.bottom_tabs.addTab(self.feat_table, "Features")

        # Tab 2: Restriction Enzymes & Non-Cutters
        enz_tab = QWidget(self.bottom_tabs)
        enz_lay = QVBoxLayout(enz_tab)
        enz_lay.setContentsMargins(4, 4, 4, 4)

        self.enz_table = QTableWidget(0, 6, enz_tab)
        self.enz_table.setHorizontalHeaderLabels(
            ["On Map", "Enzyme", "Site", "Cuts", "Cut Position(s)", "Overhang"]
        )
        self.enz_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.enz_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.enz_table.itemChanged.connect(self._on_enzyme_table_item_changed)
        enz_lay.addWidget(self.enz_table, stretch=1)

        self.non_cutters_lbl = QLabel("Non-Cutting Enzymes (0 cuts): None selected", enz_tab)
        enz_lay.addWidget(self.non_cutters_lbl)
        self.non_cutters_box = QTextEdit(enz_tab)
        self.non_cutters_box.setReadOnly(True)
        self.non_cutters_box.setMaximumHeight(64)
        self.non_cutters_box.setVisible(False)
        enz_lay.addWidget(self.non_cutters_box)

        self.bottom_tabs.addTab(enz_tab, "Restriction Enzymes")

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

        tb.addSeparator()
        feat_act = QAction(
            get_qicon("seq.features", theme_name=self.preferences.ui_theme),
            "Select Features...",
            self,
        )
        feat_act.triggered.connect(self.open_feature_selector)
        self._icon_actions.append(("seq.features", feat_act))
        tb.addAction(feat_act)

        enz_act = QAction(
            get_qicon("tool.digest", theme_name=self.preferences.ui_theme),
            "Select Enzymes...",
            self,
        )
        enz_act.triggered.connect(self.open_enzyme_selector)
        self._icon_actions.append(("tool.digest", enz_act))
        tb.addAction(enz_act)

        pcr_act = QAction(
            get_qicon("seq.primers", theme_name=self.preferences.ui_theme),
            "Virtual PCR...",
            self,
        )
        pcr_act.triggered.connect(self.open_virtual_pcr)
        self._icon_actions.append(("seq.primers", pcr_act))
        tb.addAction(pcr_act)

        recomb_act = QAction(
            get_qicon("seq.revcomp", theme_name=self.preferences.ui_theme),
            "Recombination...",
            self,
        )
        recomb_act.triggered.connect(self.open_recombination_window)
        self._icon_actions.append(("seq.revcomp", recomb_act))
        tb.addAction(recomb_act)

        tb.addSeparator()
        self.enz_chk = QCheckBox("Show Enzymes", tb)
        self.enz_chk.setChecked(True)
        self.enz_chk.toggled.connect(self._on_enz_toggled)
        tb.addWidget(self.enz_chk)

        self.show_table_chk = QCheckBox("Show Feature Table", tb)
        self.show_table_chk.setChecked(True)
        self.show_table_chk.toggled.connect(self._on_show_table_toggled)
        tb.addWidget(self.show_table_chk)

        tb.addSeparator()
        zi_act = QAction(
            get_qicon("view.zoom_in", theme_name=self.preferences.ui_theme),
            "Zoom In",
            self,
        )
        zi_act.triggered.connect(lambda: self.adjust_zoom(0.25))
        self._icon_actions.append(("view.zoom_in", zi_act))
        tb.addAction(zi_act)

        zo_act = QAction(
            get_qicon("view.zoom_out", theme_name=self.preferences.ui_theme),
            "Zoom Out",
            self,
        )
        zo_act.triggered.connect(lambda: self.adjust_zoom(-0.25))
        self._icon_actions.append(("view.zoom_out", zo_act))
        tb.addAction(zo_act)

        zr_act = QAction("100%", self)
        zr_act.setToolTip("Reset Map Zoom to 100%")
        zr_act.triggered.connect(lambda: self.set_zoom(1.0))
        tb.addAction(zr_act)

        tb.addSeparator()
        exp_act = QAction(
            get_qicon("file.export", theme_name=self.preferences.ui_theme),
            "Export SVG...",
            self,
        )
        exp_act.triggered.connect(self.export_svg)
        self._icon_actions.append(("file.export", exp_act))
        tb.addAction(exp_act)

    def _selected_cutting_sites(self) -> list[RestrictionSite]:
        sites: list[RestrictionSite] = []
        for name in self.selected_enzymes:
            if name not in self.map_visible_enzymes:
                continue
            sites.extend(self._enzyme_scan.sites_by_enzyme.get(name, []))
        sites.sort(key=lambda st: (st.cut_top, st.enzyme))
        return sites

    def _selected_non_cutters(self) -> list[str]:
        return sorted(
            (n for n in self.selected_enzymes if self._enzyme_scan.cut_counts.get(n, 0) == 0),
            key=lambda s: s.lower(),
        )

    def _apply_selections(self) -> None:
        self.canvas.visible_feature_indices = set(self.map_visible_features)
        self.canvas.sites = self._selected_cutting_sites()
        self.canvas.update()
        self._refresh_bottom_tables()

    def _refresh_bottom_tables(self) -> None:
        # Populate Features Table
        seq_len = max(1, self.record.ungapped_length)
        feat_rows = []
        for idx, ann in enumerate(self.record.annotations):
            if idx not in self.table_visible_features:
                continue
            segs = ann.resolved_segments(seq_len)
            if len(segs) > 1:
                coord_str = ", ".join(f"{s}..{e}" for s, e in segs)
                total_len = sum(max(0, e - s + 1) for s, e in segs)
            elif segs:
                s, e = segs[0]
                coord_str = f"{s}..{e}"
                total_len = max(0, e - s + 1)
            else:
                coord_str = f"{ann.start}..{ann.end}"
                total_len = max(0, ann.end - ann.start + 1)
            feat_rows.append((idx, ann.label or ann.name, ann.category or "", ann.strand or ".", coord_str, str(total_len)))

        self._table_row_ann_indices = [r[0] for r in feat_rows]
        self.feat_table.setRowCount(len(feat_rows))
        for r_i, (_idx, lbl, cat, strand, coord, length_s) in enumerate(feat_rows):
            for c_i, val in enumerate((lbl, cat, strand, coord, length_s)):
                self.feat_table.setItem(r_i, c_i, QTableWidgetItem(val))
        self.feat_table.resizeColumnsToContents()
        self.bottom_tabs.setTabText(0, f"Features ({len(feat_rows)})")

        # Populate Restriction Enzymes Table (cutting) + Non-Cutters box
        cutting_names = sorted(
            (n for n in self.selected_enzymes if self._enzyme_scan.cut_counts.get(n, 0) > 0),
            key=lambda s: s.lower(),
        )
        non_cutters = self._selected_non_cutters()

        self._populating_enz_table = True
        try:
            self.enz_table.setRowCount(len(cutting_names))
            for r_i, name in enumerate(cutting_names):
                enz = self._enzyme_scan.enzymes[name]
                sites = self._enzyme_scan.sites_by_enzyme.get(name, [])
                pos_str = ", ".join(str(st.cut_top) for st in sites)

                chk_item = QTableWidgetItem("")
                chk_item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
                chk_item.setCheckState(
                    Qt.CheckState.Checked
                    if name in self.map_visible_enzymes
                    else Qt.CheckState.Unchecked
                )
                self.enz_table.setItem(r_i, 0, chk_item)

                for c_i, val in enumerate(
                    (name, enz.formatted_site, str(len(sites)), pos_str, enz.overhang),
                    start=1,
                ):
                    self.enz_table.setItem(r_i, c_i, QTableWidgetItem(val))
            self.enz_table.resizeColumnsToContents()
        finally:
            self._populating_enz_table = False

        if non_cutters:
            self.non_cutters_lbl.setText(f"Non-Cutting Enzymes (0 cuts): {len(non_cutters)}")
            self.non_cutters_box.setPlainText(", ".join(non_cutters))
            self.non_cutters_box.setVisible(True)
        else:
            self.non_cutters_lbl.setText("Non-Cutting Enzymes (0 cuts): None selected")
            self.non_cutters_box.clear()
            self.non_cutters_box.setVisible(False)

        self.bottom_tabs.setTabText(
            1, f"Restriction Enzymes ({len(cutting_names)} cut / {len(non_cutters)} non-cut)"
        )

    def _on_enzyme_table_item_changed(self, item: QTableWidgetItem) -> None:
        if self._populating_enz_table or item.column() != 0:
            return
        name_item = self.enz_table.item(item.row(), 1)
        if name_item is None:
            return
        enz_name = name_item.text()
        if item.checkState() == Qt.CheckState.Checked:
            self.map_visible_enzymes.add(enz_name)
        else:
            self.map_visible_enzymes.discard(enz_name)
        self.canvas.sites = self._selected_cutting_sites()
        self.canvas.update()

    def _on_feature_row_selected(self) -> None:
        rows = sorted({idx.row() for idx in self.feat_table.selectedIndexes()})
        if rows and 0 <= rows[0] < len(self._table_row_ann_indices):
            self.canvas.highlighted_ann_index = self._table_row_ann_indices[rows[0]]
        else:
            self.canvas.highlighted_ann_index = None
        self.canvas.update()

    def open_feature_selector(self) -> None:
        dlg = QtMapFeatureSelectionDialog(
            self.record,
            map_visible=self.map_visible_features,
            table_visible=self.table_visible_features,
            parent=self,
        )
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self.map_visible_features = dlg.map_visible_indices
            self.table_visible_features = dlg.table_visible_indices
            self._apply_selections()

    def open_enzyme_selector(self) -> None:
        dlg = QtEnzymeSelectorDialog(
            self.record,
            initial_selected=self.selected_enzymes,
            deduplicate_isoschizomers=self._deduplicate_isoschizomers,
            parent=self,
        )
        if dlg.exec() == QDialog.DialogCode.Accepted:
            prev_selected = set(self.selected_enzymes)
            self._deduplicate_isoschizomers = dlg.deduplicate_isoschizomers
            self._enzyme_scan = dlg.selector.scan_result
            self.selected_enzymes = dlg.selected_enzymes
            newly_added = self.selected_enzymes - prev_selected
            self.map_visible_enzymes = (self.map_visible_enzymes & self.selected_enzymes) | newly_added
            self._apply_selections()

    def adjust_zoom(self, delta: float) -> None:
        self.set_zoom(self.canvas.zoom_factor + delta)

    def set_zoom(self, factor: float) -> None:
        self.canvas.set_zoom(factor)
        self.statusBar().showMessage(f'Map zoom: {int(round(self.canvas.zoom_factor * 100))}%')

    def _on_mode_changed(self, mode: str) -> None:
        self.canvas.map_mode = "circular" if mode == "circular" else "linear"
        self.canvas.update()

    def _on_enz_toggled(self, checked: bool) -> None:
        self.canvas.show_enzymes = bool(checked)
        self.canvas.update()

    def _on_show_table_toggled(self, checked: bool) -> None:
        self.bottom_tabs.setVisible(bool(checked))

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
                show_enzymes=self.canvas.show_enzymes,
                visible_feature_indices=self.map_visible_features,
                table_feature_indices=self.table_visible_features,
                selected_sites=self._selected_cutting_sites(),
                non_cutting_enzymes=self._selected_non_cutters(),
                include_feature_table=self.show_table_chk.isChecked(),
            )
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(svg)
            self.statusBar().showMessage(f"Exported SVG map to {path}")
        except Exception as exc:
            QMessageBox.critical(self, "SVG Export Error", str(exc))

    def _find_owner_open_callback(self):
        p = self._owner_window or self.parent()
        visited: set[int] = set()
        while p is not None and id(p) not in visited:
            visited.add(id(p))
            if hasattr(p, "open_records_or_reuse"):
                return lambda recs, title, _p=p: _p.open_records_or_reuse(recs, current_file=title)
            p = getattr(p, "_owner_window", None) or (p.parent() if callable(getattr(p, "parent", None)) else None)
        return None

    def _track_child_window(self, win) -> None:
        self._child_windows.append(win)
        win.destroyed.connect(
            lambda _obj=None, _w=win: self._child_windows.remove(_w) if _w in self._child_windows else None
        )

    def open_virtual_pcr(self) -> None:
        from .pcr_window import QtVirtualPcrWindow

        open_recs: list[SequenceRecord] = [self.record]
        seen = {(self.record.name, self.record.ungapped_sequence_str)}
        on_open = self._find_owner_open_callback()
        app = QApplication.instance()
        if app is not None:
            for w in app.topLevelWidgets():
                ctrl = getattr(w, "controller", None)
                recs = getattr(ctrl, "records", None)
                if isinstance(recs, list):
                    for rec in recs:
                        sig = (rec.name, rec.ungapped_sequence_str)
                        if sig not in seen:
                            seen.add(sig)
                            open_recs.append(rec)
        win = QtVirtualPcrWindow(
            records=[self.record],
            open_window_records=open_recs,
            initial_record_idx=0,
            on_open_records=on_open,
            preferences=self.preferences,
            parent=None,
        )
        win.show()
        self._pcr_win = win
        self._track_child_window(win)

    def open_recombination_window(self) -> None:
        from .recombination_dialog import QtRecombinationWindow

        on_open = self._find_owner_open_callback()

        def _apply_site_anns(_rec_idx: int, anns: list) -> None:
            self.record.annotations = [a.clone() for a in anns]
            self.map_visible_features = set(range(len(self.record.annotations)))
            self.table_visible_features = set(range(len(self.record.annotations)))
            self._apply_selections()
            self.statusBar().showMessage(f"Updated recombination site annotations ({len(anns)} total features).")

        win = QtRecombinationWindow(
            records=[self.record],
            initial_record_idx=0,
            on_open_records=on_open,
            on_apply_site_annotations=_apply_site_anns,
            preferences=self.preferences,
            parent=None,
        )
        win.show()
        self._recomb_win = win
        self._track_child_window(win)
