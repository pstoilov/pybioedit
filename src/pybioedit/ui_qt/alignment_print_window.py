"""PySide6 Multiple Alignment Graphics Export & Live Preview Window."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QByteArray, QMarginsF, QRectF, Qt
from PySide6.QtGui import QColor, QImage, QPageLayout, QPageSize, QPainter, QPdfWriter
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from ..config.preferences import UserPreferences
from ..io.alignment_export import (
    AlignmentGraphicOptions,
    export_alignment_graphic_svg,
    render_alignment_graphic_svg_pages,
)
from ..io.sequence_export import PAGE_PRESETS_PT, PageSetup
from ..models import SequenceRecord

try:
    from PySide6.QtSvg import QSvgRenderer

    HAS_QT_SVG = True
except Exception:
    QSvgRenderer = None  # type: ignore[assignment]
    HAS_QT_SVG = False


class _SvgPageCanvas(QWidget):
    """Renders a single SVG page with zoom scaling."""

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._renderer = None
        self._zoom: float = 1.0
        self.setMinimumSize(480, 360)

    def set_svg(self, svg_text: str) -> None:
        self._renderer = None
        if svg_text and HAS_QT_SVG and QSvgRenderer is not None:
            r = QSvgRenderer(QByteArray(svg_text.encode("utf-8")))
            if r.isValid():
                self._renderer = r
        self._sync_size()
        self.update()

    def set_zoom(self, zoom: float) -> None:
        self._zoom = max(0.35, min(3.5, float(zoom)))
        self._sync_size()
        self.update()

    def _sync_size(self) -> None:
        w, h = 612, 792
        if self._renderer is not None:
            sz = self._renderer.defaultSize()
            if sz.width() > 0 and sz.height() > 0:
                w, h = sz.width(), sz.height()
        self.setFixedSize(int(w * self._zoom), int(h * self._zoom))

    def paintEvent(self, _event) -> None:
        painter = QPainter(self)
        painter.fillRect(self.rect(), QColor("#ffffff"))
        if self._renderer is not None:
            self._renderer.render(painter, QRectF(0, 0, self.width(), self.height()))
        else:
            painter.setPen(QColor("#607d8b"))
            painter.drawText(
                self.rect(),
                Qt.AlignmentFlag.AlignCenter,
                "SVG preview requires PySide6.QtSvg (SVG export still works).",
            )
        painter.end()


class QtAlignmentPrintExportWindow(QMainWindow):
    """Non-modal window for configuring, previewing, and exporting multiple alignment graphics."""

    def __init__(
        self,
        records: list[SequenceRecord],
        seq_type: str = "DNA",
        shade_mode: str = "Color",
        consensus_threshold: float = 0.70,
        reference_row: int | None = None,
        preferences: UserPreferences | None = None,
        selected_indices: list[int] | None = None,
        parent=None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Export Alignment Graphic (SVG / PDF / PNG)")
        self.resize(1040, 720)

        self._all_records = list(records)
        valid_sel = [i for i in (selected_indices or []) if 0 <= i < len(self._all_records)]
        self._selected_indices = valid_sel
        self._records = [self._all_records[i] for i in valid_sel] if valid_sel else list(self._all_records)
        self._prefs = preferences or UserPreferences()
        self._pages: list[str] = []
        self._current_page: int = 0

        central = QWidget(self)
        self.setCentralWidget(central)
        root = QHBoxLayout(central)

        splitter = QSplitter(Qt.Orientation.Horizontal, central)
        root.addWidget(splitter)

        # --- Left controls ---
        left = QWidget(splitter)
        left_layout = QVBoxLayout(left)

        box = QGroupBox("Alignment Export Settings", left)
        form = QFormLayout(box)

        self.title_edit = QLineEdit("", box)
        self.title_edit.setPlaceholderText("Optional figure title")
        form.addRow("Title:", self.title_edit)

        self.page_cb = QComboBox(box)
        for preset in PAGE_PRESETS_PT:
            self.page_cb.addItem(preset, preset)
        form.addRow("Page Size:", self.page_cb)

        self.orient_cb = QComboBox(box)
        self.orient_cb.addItem("Landscape", "landscape")
        self.orient_cb.addItem("Portrait", "portrait")
        form.addRow("Orientation:", self.orient_cb)

        self.seq_type_cb = QComboBox(box)
        self.seq_type_cb.addItems(["DNA", "PROTEIN"])
        self.seq_type_cb.setCurrentText("PROTEIN" if seq_type.upper() in ("PROTEIN", "AA") else "DNA")
        form.addRow("Sequence Type:", self.seq_type_cb)

        self.shade_cb = QComboBox(box)
        self.shade_cb.addItems(["Color", "Identity", "Conservation", "Dots"])
        if shade_mode in ("Color", "Identity", "Conservation", "Dots"):
            self.shade_cb.setCurrentText(shade_mode)
        form.addRow("Shading Mode:", self.shade_cb)

        self.ref_cb = QComboBox(box)
        self.ref_cb.addItem("Consensus", None)
        for idx, rec in enumerate(self._records):
            self.ref_cb.addItem(f"{idx + 1}. {rec.name}", idx)
        if reference_row is not None and 0 <= reference_row < len(self._records):
            self.ref_cb.setCurrentIndex(reference_row + 1)
        form.addRow("Reference:", self.ref_cb)

        self.thresh_sb = QDoubleSpinBox(box)
        self.thresh_sb.setRange(0.10, 1.00)
        self.thresh_sb.setSingleStep(0.05)
        self.thresh_sb.setValue(float(consensus_threshold))
        form.addRow("Threshold:", self.thresh_sb)

        font_row = QHBoxLayout()
        btn_sz_dn = QPushButton("Size -", box)
        btn_sz_up = QPushButton("Size +", box)
        self.font_sb = QDoubleSpinBox(box)
        self.font_sb.setRange(5.0, 18.0)
        self.font_sb.setSingleStep(0.5)
        self.font_sb.setValue(9.0)
        self.font_sb.setSuffix(" pt")
        btn_sz_dn.clicked.connect(lambda: self.adjust_size(-1.0))
        btn_sz_up.clicked.connect(lambda: self.adjust_size(1.0))
        font_row.addWidget(btn_sz_dn)
        font_row.addWidget(self.font_sb, stretch=1)
        font_row.addWidget(btn_sz_up)
        form.addRow("Font Size:", font_row)

        self.selected_only_chk = QCheckBox(
            f"Selected sequences only ({len(self._selected_indices)} of {len(self._all_records)})"
            if self._selected_indices
            else "Selected sequences only",
            box,
        )
        self.selected_only_chk.setChecked(bool(self._selected_indices))
        self.selected_only_chk.setEnabled(bool(self._selected_indices))
        form.addRow("", self.selected_only_chk)

        self.ruler_chk = QCheckBox("Show alignment position ruler", box)
        self.ruler_chk.setChecked(True)
        self.pos_chk = QCheckBox("Show sequence start/end positions", box)
        self.pos_chk.setChecked(True)
        self.cons_chk = QCheckBox("Show consensus row", box)
        self.cons_chk.setChecked(True)

        form.addRow("", self.ruler_chk)
        form.addRow("", self.pos_chk)
        form.addRow("", self.cons_chk)
        left_layout.addWidget(box)

        exp_row = QVBoxLayout()
        btn_svg = QPushButton("Export SVG...", left)
        btn_pdf = QPushButton("Export PDF...", left)
        btn_png = QPushButton("Export PNG...", left)
        btn_svg.clicked.connect(self.export_svg)
        btn_pdf.clicked.connect(self.export_pdf)
        btn_png.clicked.connect(self.export_png)
        exp_row.addWidget(btn_svg)
        exp_row.addWidget(btn_pdf)
        exp_row.addWidget(btn_png)
        left_layout.addLayout(exp_row)
        left_layout.addStretch(1)

        # --- Right preview ---
        right = QWidget(splitter)
        right_layout = QVBoxLayout(right)

        nav = QHBoxLayout()
        self.prev_btn = QPushButton("< Prev", right)
        self.page_lbl = QLabel("Page 1 / 1", right)
        self.next_btn = QPushButton("Next >", right)
        btn_zin = QPushButton("Zoom +", right)
        btn_zout = QPushButton("Zoom -", right)
        btn_zreset = QPushButton("100%", right)
        self.prev_btn.clicked.connect(lambda: self._go_page(self._current_page - 1))
        self.next_btn.clicked.connect(lambda: self._go_page(self._current_page + 1))
        btn_zin.clicked.connect(lambda: self._canvas.set_zoom(self._canvas._zoom * 1.2))
        btn_zout.clicked.connect(lambda: self._canvas.set_zoom(self._canvas._zoom / 1.2))
        btn_zreset.clicked.connect(lambda: self._canvas.set_zoom(1.0))
        for w in (self.prev_btn, self.page_lbl, self.next_btn, btn_zin, btn_zout, btn_zreset):
            nav.addWidget(w)
        nav.addStretch(1)
        right_layout.addLayout(nav)

        self._scroll = QScrollArea(right)
        self._scroll.setWidgetResizable(False)
        self._canvas = _SvgPageCanvas(self._scroll)
        self._scroll.setWidget(self._canvas)
        right_layout.addWidget(self._scroll, stretch=1)

        splitter.setSizes([310, 710])

        # Live preview connections
        for sig in (
            self.title_edit.textChanged,
            self.page_cb.currentIndexChanged,
            self.orient_cb.currentIndexChanged,
            self.seq_type_cb.currentIndexChanged,
            self.shade_cb.currentIndexChanged,
            self.ref_cb.currentIndexChanged,
            self.thresh_sb.valueChanged,
            self.selected_only_chk.toggled,
            self.font_sb.valueChanged,
            self.ruler_chk.toggled,
            self.pos_chk.toggled,
            self.cons_chk.toggled,
        ):
            sig.connect(self.refresh_preview)

        self.refresh_preview()

    def build_page_setup(self) -> PageSetup:
        return PageSetup(
            preset=str(self.page_cb.currentData() or "US Letter"),
            orientation=str(self.orient_cb.currentData() or "landscape"),
        )

    def adjust_size(self, delta: float) -> None:
        self.font_sb.setValue(max(5.0, min(18.0, float(self.font_sb.value()) + float(delta))))

    def active_records(self) -> list[SequenceRecord]:
        if self.selected_only_chk.isChecked() and self._selected_indices:
            return [self._all_records[i] for i in self._selected_indices]
        return list(self._all_records)

    def build_options(self) -> AlignmentGraphicOptions:
        return AlignmentGraphicOptions(
            seq_type=self.seq_type_cb.currentText(),
            shade_mode=self.shade_cb.currentText(),
            consensus_threshold=float(self.thresh_sb.value()),
            reference_row=self.ref_cb.currentData(),
            block_size=10,
            blocks_per_line=None,
            font_size=float(self.font_sb.value()),
            font_family=self._prefs.font_family or "Courier New",
            show_ruler=bool(self.ruler_chk.isChecked()),
            show_seq_positions=bool(self.pos_chk.isChecked()),
            show_consensus=bool(self.cons_chk.isChecked()),
            title=self.title_edit.text().strip(),
            nuc_colors=self._prefs.resolved_nuc_colors(),
            aa_colors=self._prefs.resolved_aa_colors(),
        )

    def refresh_preview(self) -> None:
        self._records = self.active_records()
        self._pages = render_alignment_graphic_svg_pages(
            self._records,
            options=self.build_options(),
            page=self.build_page_setup(),
        )
        self._current_page = max(0, min(self._current_page, max(0, len(self._pages) - 1)))
        self._update_page_view()

    def _go_page(self, idx: int) -> None:
        if 0 <= idx < len(self._pages):
            self._current_page = idx
            self._update_page_view()

    def _update_page_view(self) -> None:
        total = max(1, len(self._pages))
        self.page_lbl.setText(f"Page {self._current_page + 1} / {total}")
        self.prev_btn.setEnabled(self._current_page > 0)
        self.next_btn.setEnabled(self._current_page < len(self._pages) - 1)
        if self._pages:
            self._canvas.set_svg(self._pages[self._current_page])

    def export_svg(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Export Alignment SVG", "alignment.svg", "SVG Files (*.svg)")
        if not path:
            return
        written = export_alignment_graphic_svg(
            path,
            self._records,
            options=self.build_options(),
            page=self.build_page_setup(),
        )
        self.statusBar().showMessage(f"Exported {len(written)} SVG file(s) to {Path(path).parent}")

    def export_pdf(self) -> None:
        if not HAS_QT_SVG or QSvgRenderer is None:
            QMessageBox.warning(self, "Export PDF", "PySide6.QtSvg is required for PDF export.")
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export Alignment PDF", "alignment.pdf", "PDF Files (*.pdf)")
        if not path:
            return
        pg = self.build_page_setup()
        pw, ph = pg.page_size_pt()
        writer = QPdfWriter(path)
        writer.setPageSize(QPageSize(QPageSize.PageSizeId.Letter))
        if pg.orientation == "landscape":
            writer.setPageOrientation(QPageLayout.Orientation.Landscape)
        else:
            writer.setPageOrientation(QPageLayout.Orientation.Portrait)
        writer.setPageMargins(QMarginsF(0, 0, 0, 0))
        painter = QPainter(writer)
        for idx, svg_text in enumerate(self._pages):
            if idx > 0:
                writer.newPage()
            renderer = QSvgRenderer(QByteArray(svg_text.encode("utf-8")))
            renderer.render(painter, QRectF(0, 0, writer.width(), writer.height()))
        painter.end()
        self.statusBar().showMessage(f"Exported {len(self._pages)}-page PDF to {path}")

    def export_png(self) -> None:
        if not HAS_QT_SVG or QSvgRenderer is None:
            QMessageBox.warning(self, "Export PNG", "PySide6.QtSvg is required for PNG export.")
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export Alignment PNG", "alignment.png", "PNG Images (*.png)")
        if not path:
            return
        target = Path(path)
        scale = 2.0
        for idx, svg_text in enumerate(self._pages, start=1):
            renderer = QSvgRenderer(QByteArray(svg_text.encode("utf-8")))
            sz = renderer.defaultSize()
            w = max(100, int(sz.width() * scale))
            h = max(100, int(sz.height() * scale))
            img = QImage(w, h, QImage.Format.Format_ARGB32)
            img.fill(QColor("#ffffff"))
            painter = QPainter(img)
            renderer.render(painter, QRectF(0, 0, w, h))
            painter.end()
            out_path = target if len(self._pages) == 1 else target.with_name(f"{target.stem}_page{idx}.png")
            img.save(str(out_path), "PNG")
        self.statusBar().showMessage(f"Exported {len(self._pages)} PNG image(s).")
