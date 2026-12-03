"""PySide6 Print / Graphical Export Window matching Tkinter's SequencePrintExportWindow with live preview."""

from __future__ import annotations

from typing import Callable

from PySide6.QtCore import QPointF, QRectF, QSize, Qt
from PySide6.QtGui import QAction, QColor, QFont, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QToolBar,
    QVBoxLayout,
    QWidget,
)

from ..io.sequence_export import (
    PAGE_PRESETS_PT,
    PageSetup,
    SequenceGraphicOptions,
    _build_sequence_scene,
    _compute_page_bands_scene_units,
    compute_box_residues_per_line,
    export_annotated_sequence_graphic,
)
from ..models import SequenceRecord
from ..config.preferences import UserPreferences, load_preferences
from .icons import get_qicon, is_dark_ui_theme


class QtFeatureVisibilityDialog(QDialog):
    """Non-destructive checklist dialog controlling which annotations appear in print/export."""

    def __init__(
        self,
        record: SequenceRecord,
        hidden_indices: set[int],
        on_change: Callable[[set[int]], None],
        parent=None,
    ):
        super().__init__(parent)
        self.record = record
        self._on_change = on_change
        self.setWindowTitle(f"Feature Visibility — {record.name}")
        self.resize(440, 400)

        lay = QVBoxLayout(self)
        lay.addWidget(QLabel("Uncheck features to hide them in the exported graphic (record is not modified):", self))

        self.list_w = QListWidget(self)
        for idx, ann in enumerate(record.annotations):
            it = QListWidgetItem(f"{ann.label}  [{ann.category}: {ann.start}..{ann.end}]")
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(Qt.CheckState.Unchecked if idx in hidden_indices else Qt.CheckState.Checked)
            it.setData(Qt.ItemDataRole.UserRole, idx)
            self.list_w.addItem(it)
        self.list_w.itemChanged.connect(lambda _it: self._emit_hidden())
        lay.addWidget(self.list_w, stretch=1)

        bar = QHBoxLayout()
        b_all = QPushButton("Show All", self)
        b_all.clicked.connect(lambda: self._set_all(True))
        b_none = QPushButton("Hide All", self)
        b_none.clicked.connect(lambda: self._set_all(False))
        b_close = QPushButton("Close", self)
        b_close.clicked.connect(self.close)
        bar.addWidget(b_all)
        bar.addWidget(b_none)
        bar.addStretch(1)
        bar.addWidget(b_close)
        lay.addLayout(bar)

    def _set_all(self, visible: bool) -> None:
        self.list_w.blockSignals(True)
        state = Qt.CheckState.Checked if visible else Qt.CheckState.Unchecked
        for row in range(self.list_w.count()):
            it = self.list_w.item(row)
            if it is not None:
                it.setCheckState(state)
        self.list_w.blockSignals(False)
        self._emit_hidden()

    def _emit_hidden(self) -> None:
        hidden: set[int] = set()
        for row in range(self.list_w.count()):
            it = self.list_w.item(row)
            if it is not None and it.checkState() != Qt.CheckState.Checked:
                hidden.add(int(it.data(Qt.ItemDataRole.UserRole)))
        self._on_change(hidden)


class _QtPrintPreviewCanvas(QWidget):
    """QPainter live preview of paginated annotated sequence sheets."""

    def __init__(self, preferences: UserPreferences | None = None, parent=None):
        super().__init__(parent)
        self.preferences = preferences or load_preferences()
        self._scene = None
        self._page = None
        self._bands: list[tuple[float, float]] = []
        self._view_zoom: float = 1.0
        self._scale_px_per_pt: float = 1.0

    def set_scene(self, scene, page: PageSetup, bands: list[tuple[float, float]], view_zoom: float) -> None:
        self._scene = scene
        self._page = page
        self._bands = bands
        self._view_zoom = view_zoom
        pw_pt, ph_pt = page.page_size_pt()
        self._scale_px_per_pt = 1.05 * view_zoom
        sheet_w = int(round(pw_pt * self._scale_px_per_pt))
        sheet_h = int(round(ph_pt * self._scale_px_per_pt))
        n_pages = max(1, len(bands))
        gap = 24
        self.setMinimumSize(sheet_w + 48, n_pages * (sheet_h + gap) + 32)
        self.update()

    def paintEvent(self, _event) -> None:
        painter = QPainter(self)
        try:
            painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)
            ui_theme = self.preferences.resolved_ui_theme()
            is_dark = is_dark_ui_theme(self.preferences.ui_theme)
            backdrop = QColor(ui_theme["canvas_bg"]) if is_dark else QColor("#eef2f5")
            painter.fillRect(self.rect(), backdrop)
            if self._scene is None or self._page is None:
                return

            pw_pt, ph_pt = self._page.page_size_pt()
            box_w_pt, box_h_pt = self._page.sequence_box_pt()
            sc = self._scale_px_per_pt
            sheet_w = pw_pt * sc
            sheet_h = ph_pt * sc
            left_x = max(20.0, (self.width() - sheet_w) / 2.0)
            margin_x = max(12.0, (pw_pt - box_w_pt) / 2.0) * sc
            margin_y = max(12.0, (ph_pt - box_h_pt) / 2.0) * sc

            sheet_pen = QPen(QColor("#b0bec5"), 1)
            box_pen = QPen(QColor("#cfd8dc"), 1, Qt.PenStyle.DashLine)
            color_cache: dict[str, QColor] = {}
            pen_cache: dict[str, QPen] = {}

            def _col(hex_s: str) -> QColor:
                c = color_cache.get(hex_s)
                if c is None:
                    c = QColor(hex_s)
                    color_cache[hex_s] = c
                return c

            def _pen(hex_s: str) -> QPen:
                p = pen_cache.get(hex_s)
                if p is None:
                    p = QPen(_col(hex_s))
                    pen_cache[hex_s] = p
                return p

            bands = self._bands or [(0.0, self._scene.height, 1.0)]
            for page_idx, (y_start, band_h, band_sc) in enumerate(bands):
                y_end = y_start + band_h
                eff_sc = sc * band_sc
                sheet_y = 16.0 + page_idx * (sheet_h + 24.0)
                painter.fillRect(QRectF(left_x, sheet_y, sheet_w, sheet_h), QColor("#ffffff"))
                painter.setPen(sheet_pen)
                painter.drawRect(QRectF(left_x, sheet_y, sheet_w, sheet_h))
                box_rect = QRectF(left_x + margin_x, sheet_y + margin_y, box_w_pt * sc, box_h_pt * sc)
                painter.setPen(box_pen)
                painter.drawRect(box_rect)

                ox = left_x + margin_x
                oy = sheet_y + margin_y - y_start * eff_sc

                painter.save()
                painter.setClipRect(box_rect)

                for rx, ry, rw, rh, fill_hex, stroke_hex, sw in self._scene.rects:
                    if ry + rh <= y_start or ry >= y_end:
                        continue
                    r = QRectF(ox + rx * eff_sc, oy + ry * eff_sc, rw * eff_sc, rh * eff_sc)
                    if fill_hex and fill_hex != "none":
                        painter.fillRect(r, _col(fill_hex))
                    if stroke_hex and stroke_hex != "none" and sw > 0:
                        painter.setPen(QPen(_col(stroke_hex), max(0.8, sw * eff_sc)))
                        painter.drawRect(r)

                for pts, fill_hex, stroke_hex, sw in self._scene.polygons:
                    if not pts:
                        continue
                    ys = [p[1] for p in pts]
                    if max(ys) <= y_start or min(ys) >= y_end:
                        continue
                    poly = QPolygonF([QPointF(ox + px * eff_sc, oy + py * eff_sc) for px, py in pts])
                    painter.setBrush(_col(fill_hex) if (fill_hex and fill_hex != "none") else Qt.BrushStyle.NoBrush)
                    if stroke_hex and stroke_hex != "none" and sw > 0:
                        painter.setPen(QPen(_col(stroke_hex), max(0.8, sw * eff_sc)))
                    else:
                        painter.setPen(Qt.PenStyle.NoPen)
                    painter.drawPolygon(poly)
                painter.setBrush(Qt.BrushStyle.NoBrush)

                for lx0, ly0, lx1, ly1, stroke_hex, sw, dashed in self._scene.lines:
                    if max(ly0, ly1) <= y_start or min(ly0, ly1) >= y_end:
                        continue
                    pen = QPen(
                        _col(stroke_hex),
                        max(1.0, sw * eff_sc),
                        Qt.PenStyle.DashLine if dashed else Qt.PenStyle.SolidLine,
                    )
                    painter.setPen(pen)
                    painter.drawLine(
                        int(ox + lx0 * eff_sc),
                        int(oy + ly0 * eff_sc),
                        int(ox + lx1 * eff_sc),
                        int(oy + ly1 * eff_sc),
                    )

                for tx, ty, txt, fsz, fill_hex, anchor, bold in self._scene.texts:
                    if ty <= y_start or ty - fsz > y_end:
                        continue
                    pt_sz = max(6, int(round(fsz * eff_sc * 0.85)))
                    f = QFont("Courier New", pt_sz, QFont.Weight.Bold if bold else QFont.Weight.Normal)
                    painter.setFont(f)
                    painter.setPen(_pen(fill_hex))
                    px = ox + tx * eff_sc
                    py = oy + ty * eff_sc
                    h_box = fsz * eff_sc * 1.4
                    if anchor == "middle":
                        painter.drawText(QRectF(px - 40, py - fsz * eff_sc, 80, h_box), Qt.AlignmentFlag.AlignCenter, txt)
                    elif anchor == "end":
                        painter.drawText(QRectF(px - 80, py - fsz * eff_sc, 80, h_box), Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter, txt)
                    else:
                        painter.drawText(QRectF(px, py - fsz * eff_sc, 400, h_box), Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, txt)

                painter.restore()
        finally:
            painter.end()


class QtSequencePrintExportWindow(QMainWindow):
    """PySide6 Print / Graphical Export window matching Tkinter's SequencePrintExportWindow."""

    BLOCK_SIZE = 10

    def __init__(
        self,
        record: SequenceRecord,
        is_protein: bool = False,
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.record = record
        self.is_protein = bool(is_protein or record.is_toggled_protein)
        self.preferences = preferences or load_preferences()
        self._icon_actions: list[tuple[str, QAction]] = []
        self.hidden_indices: set[int] = set()
        self.view_zoom: float = 1.0
        self.size_scale: float = 1.0

        self.setWindowTitle(f"PyBioEdit (Qt) — Print / Graphical Export: {record.name}")
        self.resize(1040, 720)

        self._build_toolbar()

        self.scroll = QScrollArea(self)
        self.scroll.setWidgetResizable(False)
        self.preview = _QtPrintPreviewCanvas(preferences=self.preferences, parent=self.scroll)
        self.scroll.setWidget(self.preview)
        self.setCentralWidget(self.scroll)

        self.redraw()

    def _build_toolbar(self) -> None:
        tb = QToolBar("Print Export Toolbar", self)
        tb.setIconSize(QSize(18, 18))
        self.addToolBar(tb)

        for key, label, slot in (
            ("file.export", "Export Graphic (SVG/PDF/PNG)", self.export_graphic),
            ("seq.features", "Feature Visibility", self.open_feature_visibility_dialog),
            ("file.save", "Apply Page / Box Settings", self.redraw),
        ):
            act = QAction(get_qicon(key, theme_name=self.preferences.ui_theme), label, self)
            act.triggered.connect(slot)
            self._icon_actions.append((key, act))
            tb.addAction(act)

        tb.addSeparator()
        sz_up = QAction("A+", self)
        sz_up.setToolTip("Increase Font & Feature Size")
        sz_up.triggered.connect(lambda: self.adjust_size(0.15))
        tb.addAction(sz_up)

        sz_dn = QAction("A-", self)
        sz_dn.setToolTip("Decrease Font & Feature Size")
        sz_dn.triggered.connect(lambda: self.adjust_size(-0.15))
        tb.addAction(sz_dn)

        for key, label, delta in (
            ("view.zoom_in", "Zoom In Preview", 0.15),
            ("view.zoom_out", "Zoom Out Preview", -0.15),
        ):
            act = QAction(get_qicon(key, theme_name=self.preferences.ui_theme), label, self)
            act.triggered.connect(lambda _checked=False, d=delta: self.adjust_zoom(d))
            self._icon_actions.append((key, act))
            tb.addAction(act)

        tb.addSeparator()
        self.preset_cb = QComboBox(tb)
        self.preset_cb.addItems(list(PAGE_PRESETS_PT.keys()) + ["Custom"])
        self.preset_cb.setCurrentText("US Letter")
        self.preset_cb.currentTextChanged.connect(lambda _v: self.redraw())
        tb.addWidget(self.preset_cb)

        self.orient_cb = QComboBox(tb)
        self.orient_cb.addItems(["portrait", "landscape"])
        self.orient_cb.currentTextChanged.connect(lambda _v: self.redraw())
        tb.addWidget(self.orient_cb)

        self.unit_cb = QComboBox(tb)
        self.unit_cb.addItems(["in", "mm", "pt"])
        self.unit_cb.currentTextChanged.connect(lambda _v: self.redraw())
        tb.addWidget(self.unit_cb)

        tb.addWidget(QLabel(" Page:", tb))
        self.custom_w_ed = QLineEdit("8.5", tb); self.custom_w_ed.setMaximumWidth(46)
        self.custom_h_ed = QLineEdit("11.0", tb); self.custom_h_ed.setMaximumWidth(46)
        tb.addWidget(self.custom_w_ed)
        tb.addWidget(self.custom_h_ed)

        tb.addWidget(QLabel(" Box:", tb))
        self.box_w_ed = QLineEdit("7.5", tb); self.box_w_ed.setMaximumWidth(46)
        self.box_h_ed = QLineEdit("10.0", tb); self.box_h_ed.setMaximumWidth(46)
        tb.addWidget(self.box_w_ed)
        tb.addWidget(self.box_h_ed)

        tb.addWidget(QLabel(" DPI:", tb))
        self.dpi_ed = QLineEdit("150", tb); self.dpi_ed.setMaximumWidth(46)
        tb.addWidget(self.dpi_ed)

        self.multipage_chk = QCheckBox("Multi-page", tb)
        self.multipage_chk.setChecked(True)
        self.multipage_chk.toggled.connect(lambda _c: self.redraw())
        tb.addWidget(self.multipage_chk)

        self.ann_trans_chk = QCheckBox("Translate CDS/ORF", tb)
        self.ann_trans_chk.setChecked(False)
        self.ann_trans_chk.setEnabled(not self.is_protein)
        self.ann_trans_chk.toggled.connect(lambda _c: self.redraw())
        tb.addWidget(self.ann_trans_chk)

    def refresh_icons(self, preferences: UserPreferences | None = None) -> None:
        if preferences is not None:
            self.preferences = preferences
            self.preview.preferences = preferences
        for key, act in self._icon_actions:
            act.setIcon(get_qicon(key, theme_name=self.preferences.ui_theme))
        self.preview.update()

    def adjust_zoom(self, delta: float) -> None:
        self.view_zoom = max(0.5, min(2.5, round(self.view_zoom + delta, 2)))
        self.redraw()

    def adjust_size(self, delta: float) -> None:
        self.size_scale = max(0.6, min(2.0, round(self.size_scale + delta, 2)))
        self.redraw()

    def open_feature_visibility_dialog(self) -> None:
        def _apply(new_hidden: set[int]) -> None:
            self.hidden_indices = set(new_hidden)
            self.redraw()

        dlg = QtFeatureVisibilityDialog(self.record, self.hidden_indices, _apply, parent=self)
        dlg.show()
        self._vis_dlg = dlg

    @staticmethod
    def _parse_float(ed: QLineEdit, default: float) -> float:
        try:
            return float(ed.text().strip())
        except ValueError:
            return default

    def build_page_setup(self) -> PageSetup:
        cw = self._parse_float(self.custom_w_ed, 8.5)
        ch = self._parse_float(self.custom_h_ed, 11.0)
        bw = self._parse_float(self.box_w_ed, 7.5)
        bh = self._parse_float(self.box_h_ed, 10.0)
        try:
            dpi = int(float(self.dpi_ed.text().strip() or "150"))
        except ValueError:
            dpi = 150
        unit = self.unit_cb.currentText()
        return PageSetup(
            preset=self.preset_cb.currentText(),  # type: ignore[arg-type]
            orientation=self.orient_cb.currentText(),  # type: ignore[arg-type]
            custom_width=cw,
            custom_height=ch,
            custom_unit=unit,  # type: ignore[arg-type]
            dpi=dpi,
            fit_to_page=not bool(self.multipage_chk.isChecked()),
            box_width=bw,
            box_height=bh,
            box_unit=unit,  # type: ignore[arg-type]
        )

    def _effective_residues_per_line(self, page: PageSetup | None = None) -> int:
        pg = page or self.build_page_setup()
        box_w_pt, _box_h_pt = pg.sequence_box_pt()
        s = self.size_scale
        return compute_box_residues_per_line(
            box_width_pt=box_w_pt,
            char_w=11.0 * s,
            block_size=self.BLOCK_SIZE,
            block_gap=10.0 * s,
            coord_pad_pt=84.0 * s,
        )

    def build_graphic_options(self) -> SequenceGraphicOptions:
        pg = self.build_page_setup()
        return SequenceGraphicOptions(
            residues_per_line=self._effective_residues_per_line(pg),
            block_size=self.BLOCK_SIZE,
            size_scale=self.size_scale,
            hidden_annotation_indices=set(self.hidden_indices),
            is_protein=self.is_protein,
            show_header=True,
            show_annotated_translations=bool(self.ann_trans_chk.isChecked()),
        )

    def redraw(self) -> None:
        page = self.build_page_setup()
        opts = self.build_graphic_options()
        scene = _build_sequence_scene(self.record, opts)
        bands = _compute_page_bands_scene_units(scene, page)
        self.preview.set_scene(scene, page, bands, self.view_zoom)
        self.statusBar().showMessage(
            f"Pages: {len(bands)} | {opts.residues_per_line} bp/line | "
            f"Size: {self.size_scale:.2f}x | Preview Zoom: {int(round(self.view_zoom * 100))}% | "
            f"Hidden features: {len(self.hidden_indices)}"
        )

    def export_graphic(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export Sequence Graphic",
            f"{self.record.name}.pdf",
            "PDF (*.pdf);;SVG (*.svg);;PNG (*.png)",
        )
        if not path:
            return
        ext = path.rsplit(".", 1)[-1].lower() if "." in path else "pdf"
        fmt = ext if ext in ("pdf", "svg", "png") else "pdf"
        try:
            page = self.build_page_setup()
            opts = self.build_graphic_options()
            export_annotated_sequence_graphic(self.record, path, fmt=fmt, page_setup=page, options=opts)
            self.statusBar().showMessage(f"Exported {fmt.upper()} to {path}")
            QMessageBox.information(self, "Export Complete", f"Saved {fmt.upper()} graphic to:\n{path}")
        except Exception as exc:
            QMessageBox.critical(self, "Export Error", str(exc))
