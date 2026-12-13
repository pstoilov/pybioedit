"""Interactive PySide6 dialog for ViennaRNA secondary structure prediction."""

from __future__ import annotations

import threading
from typing import Callable

from PySide6.QtCore import QByteArray, QRectF, Qt, QThread, Signal
from PySide6.QtGui import QColor, QFont, QImage, QPainter, QPen
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from ..config.preferences import UserPreferences
from ..models import SequenceAnnotation, SequenceRecord
from ..tools.base import ToolCancelledError, ToolJobResult, ToolJobSpec
from ..tools.vienna_rna import (
    RNAPLOT_LAYOUTS,
    RnaFoldOptions,
    RnaFoldOutput,
    ViennaRnaTool,
    detect_viennarna_installation,
    get_viennarna_version,
    plot_rna_structure,
    stems_to_annotations,
)

try:
    from PySide6.QtSvg import QSvgRenderer

    HAS_QT_SVG = True
except Exception:
    QSvgRenderer = None  # type: ignore[assignment]
    HAS_QT_SVG = False


class _ViennaRnaWorker(QThread):
    progress = Signal(str)
    finished_ok = Signal(object)
    failed = Signal(str)

    def __init__(
        self,
        spec: ToolJobSpec,
        preferences: UserPreferences,
        parent=None,
    ) -> None:
        super().__init__(parent)
        self._spec = spec
        self._prefs = preferences
        self._cancel = threading.Event()
        self._tool = ViennaRnaTool()

    def cancel(self) -> None:
        self._cancel.set()

    def run(self) -> None:
        try:
            res = self._tool.run(
                self._spec,
                prefs=self._prefs,
                cancel_event=self._cancel,
                progress_cb=lambda msg: self.progress.emit(msg),
            )
            self.finished_ok.emit(res)
        except ToolCancelledError as exc:
            self.failed.emit(str(exc))
        except Exception as exc:
            self.failed.emit(str(exc))


class _RnaPlotWorker(QThread):
    finished_ok = Signal(str, str, str, int, str)  # svg, exe, err, layout, kind
    failed = Signal(str)

    def __init__(
        self,
        sequence: str,
        structure: str,
        preferences: UserPreferences,
        layout_type: int,
        structure_kind: str,
        parent=None,
    ) -> None:
        super().__init__(parent)
        self._sequence = sequence
        self._structure = structure
        self._prefs = preferences
        self._layout_type = layout_type
        self._structure_kind = structure_kind
        self._cancel = threading.Event()

    def cancel(self) -> None:
        self._cancel.set()

    def run(self) -> None:
        try:
            svg, exe, err = plot_rna_structure(
                sequence=self._sequence,
                structure=self._structure,
                prefs=self._prefs,
                layout_type=self._layout_type,
                cancel_event=self._cancel,
            )
            self.finished_ok.emit(svg, exe, err, self._layout_type, self._structure_kind)
        except Exception as exc:
            self.failed.emit(str(exc))


class _StructurePreviewWidget(QWidget):
    """Renders `RNAplot` SVG output via QSvgRenderer, or falls back to a native arc diagram."""

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._svg_bytes: bytes = b""
        self._svg_invalid_reason: str = ""
        self._renderer = None
        self._rna_output: RnaFoldOutput | None = None
        self._zoom: float = 1.0
        self.setMinimumSize(420, 340)

    def set_result(self, output: RnaFoldOutput | None) -> None:
        self._rna_output = output
        self._svg_bytes = (output.svg_content.encode("utf-8") if output and output.svg_content else b"")
        self._renderer = None
        self._svg_invalid_reason = ""
        if self._svg_bytes:
            if HAS_QT_SVG and QSvgRenderer is not None:
                r = QSvgRenderer(QByteArray(self._svg_bytes))
                if r.isValid():
                    self._renderer = r
                else:
                    self._svg_invalid_reason = "QtSvg could not parse RNAplot SVG"
            else:
                self._svg_invalid_reason = "QtSvg unavailable"
        self._update_canvas_size()
        self.update()

    def set_zoom(self, zoom: float) -> None:
        self._zoom = max(0.3, min(4.0, float(zoom)))
        self._update_canvas_size()
        self.update()

    def _update_canvas_size(self) -> None:
        base_w, base_h = 560, 440
        if self._renderer is not None:
            sz = self._renderer.defaultSize()
            if sz.width() > 0 and sz.height() > 0:
                base_w = max(360, sz.width())
                base_h = max(320, sz.height())
        self.setFixedSize(int(base_w * self._zoom), int(base_h * self._zoom))

    def render_to_image(self) -> QImage:
        img = QImage(self.size(), QImage.Format.Format_ARGB32)
        img.fill(QColor("#ffffff"))
        painter = QPainter(img)
        self._paint_content(painter)
        painter.end()
        return img

    def paintEvent(self, _event) -> None:
        painter = QPainter(self)
        self._paint_content(painter)
        painter.end()

    def _paint_content(self, painter: QPainter) -> None:
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        painter.fillRect(self.rect(), QColor("#ffffff"))

        if self._renderer is not None:
            target = QRectF(12, 12, max(10, self.width() - 24), max(10, self.height() - 24))
            self._renderer.render(painter, target)
            return

        if self._rna_output is None:
            painter.setPen(QColor("#607d8b"))
            painter.drawText(
                self.rect(),
                Qt.AlignmentFlag.AlignCenter,
                "Run RNAfold / RNAalifold / RNAcofold to view the 2D secondary structure.",
            )
            return

        # Fallback: native base-pair arc diagram (used when RNAplot or QtSvg is unavailable)
        seq = self._rna_output.sequence.replace("&", "")
        n = max(1, len(seq))
        margin = 32.0
        w = max(100.0, self.width() - 2 * margin)
        baseline_y = self.height() - 48.0
        step = w / max(1, n - 1) if n > 1 else w

        painter.setPen(QPen(QColor("#90a4ae"), 1.5))
        painter.drawLine(int(margin), int(baseline_y), int(margin + w), int(baseline_y))

        max_arc_h = max(40.0, baseline_y - 36.0)
        for pair in self._rna_output.base_pairs:
            x1 = margin + (pair.i - 1) * step
            x2 = margin + (pair.j - 1) * step
            span = max(2.0, x2 - x1)
            arc_h = min(max_arc_h, span * 0.55)
            color = "#1565c0" if pair.pair_type == "WC" else ("#ef6c00" if pair.pair_type == "GU" else "#78909c")
            painter.setPen(QPen(QColor(color), 1.4))
            rect = QRectF(x1, baseline_y - arc_h, span, arc_h * 2.0)
            painter.drawArc(rect, 0, 180 * 16)

        reason = (
            self._rna_output.rnaplot_error
            or self._svg_invalid_reason
            or "RNAplot disabled or unavailable"
        )
        painter.setPen(QColor("#37474f"))
        painter.drawText(
            QRectF(margin, baseline_y + 10, w, 24),
            Qt.AlignmentFlag.AlignCenter,
            f"Arc Diagram Fallback ({len(self._rna_output.base_pairs)} base pairs — {reason})",
        )


class QtViennaRnaDialog(QDialog):
    """Non-modal dialog for local ViennaRNA folding (RNAfold, RNAalifold, RNAcofold)."""

    def __init__(
        self,
        records: list[SequenceRecord],
        selected_rows: set[int] | None = None,
        preferences: UserPreferences | None = None,
        on_annotate_record: Callable[[int, list[SequenceAnnotation]], None] | None = None,
        on_open_preferences: Callable[[], None] | None = None,
        parent=None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("RNA Secondary Structure (ViennaRNA)")
        self.resize(980, 680)

        self._records = records
        self._selected_rows = sorted(selected_rows or set())
        self._prefs = preferences or UserPreferences()
        self._on_annotate_record = on_annotate_record
        self._on_open_preferences = on_open_preferences
        self._worker: _ViennaRnaWorker | None = None
        self._plot_worker: _RnaPlotWorker | None = None
        self._last_output: RnaFoldOutput | None = None

        root = QVBoxLayout(self)

        # --- Installation status banner ---
        banner_row = QHBoxLayout()
        self._install_lbl = QLabel(self)
        self._install_lbl.setWordWrap(True)
        banner_row.addWidget(self._install_lbl, stretch=1)

        btn_cfg = QPushButton("Configure ViennaRNA Path...", self)
        btn_cfg.clicked.connect(self._open_prefs_or_refresh)
        banner_row.addWidget(btn_cfg)
        root.addLayout(banner_row)

        splitter = QSplitter(Qt.Orientation.Horizontal, self)
        root.addWidget(splitter, stretch=1)

        # --- Left panel: organized 4-tab parameter controls ---
        left = QWidget(splitter)
        left_layout = QVBoxLayout(left)

        self.param_tabs = QTabWidget(left)
        left_layout.addWidget(self.param_tabs, stretch=1)

        # Tab 1: General & Input
        tab_gen = QWidget(self.param_tabs)
        gen_form = QFormLayout(tab_gen)

        self.mode_cb = QComboBox(tab_gen)
        self.mode_cb.addItem("Single Sequence (RNAfold)", "fold")
        self.mode_cb.addItem("Alignment Consensus (RNAalifold)", "alifold")
        self.mode_cb.addItem("2-Sequence Dimer (RNAcofold)", "cofold")
        self.mode_cb.currentIndexChanged.connect(self._on_mode_changed)
        gen_form.addRow("Program:", self.mode_cb)

        self.seq1_cb = QComboBox(tab_gen)
        self.seq2_cb = QComboBox(tab_gen)
        for idx, rec in enumerate(self._records):
            label = f"{idx + 1}. {rec.name} ({len(rec)} nt)"
            self.seq1_cb.addItem(label, idx)
            self.seq2_cb.addItem(label, idx)
        if self._selected_rows:
            self.seq1_cb.setCurrentIndex(min(self._selected_rows[0], max(0, len(self._records) - 1)))
            if len(self._selected_rows) >= 2:
                self.seq2_cb.setCurrentIndex(min(self._selected_rows[1], max(0, len(self._records) - 1)))
            elif len(self._records) >= 2:
                self.seq2_cb.setCurrentIndex(1 if self.seq1_cb.currentIndex() == 0 else 0)
        elif len(self._records) >= 2:
            self.seq2_cb.setCurrentIndex(1)
        self.seq1_cb.currentIndexChanged.connect(self._sync_topology_checkbox)

        self._seq1_label = QLabel("Sequence:", tab_gen)
        self._seq2_label = QLabel("Second Sequence:", tab_gen)
        gen_form.addRow(self._seq1_label, self.seq1_cb)
        gen_form.addRow(self._seq2_label, self.seq2_cb)

        self.temp_sb = QDoubleSpinBox(tab_gen)
        self.temp_sb.setRange(0.0, 100.0)
        self.temp_sb.setSingleStep(1.0)
        self.temp_sb.setValue(37.0)
        self.temp_sb.setSuffix(" °C")
        gen_form.addRow("Temperature (-T):", self.temp_sb)

        self.salt_sb = QDoubleSpinBox(tab_gen)
        self.salt_sb.setRange(0.001, 5.0)
        self.salt_sb.setDecimals(3)
        self.salt_sb.setSingleStep(0.05)
        self.salt_sb.setValue(1.021)
        self.salt_sb.setSuffix(" M Na+")
        gen_form.addRow("Salt (--salt):", self.salt_sb)

        self.circ_chk = QCheckBox("Circular RNA (--circ)", tab_gen)
        gen_form.addRow("", self.circ_chk)
        self.param_tabs.addTab(tab_gen, "General")

        # Tab 2: Thermodynamics & Model
        tab_thermo = QWidget(self.param_tabs)
        thermo_form = QFormLayout(tab_thermo)

        self.dangle_cb = QComboBox(tab_thermo)
        self.dangle_cb.addItem("2 — Dangling ends on both sides (default)", 2)
        self.dangle_cb.addItem("0 — Ignore dangling ends", 0)
        self.dangle_cb.addItem("1 — Unpaired bases in at most 1 dangle", 1)
        self.dangle_cb.addItem("3 — Coaxial stacking of adjacent helices", 3)
        thermo_form.addRow("Dangle (-d):", self.dangle_cb)

        self.max_bp_span_sb = QSpinBox(tab_thermo)
        self.max_bp_span_sb.setRange(-1, 50000)
        self.max_bp_span_sb.setValue(-1)
        self.max_bp_span_sb.setSpecialValueText("Unlimited (-1)")
        thermo_form.addRow("Max BP Span:", self.max_bp_span_sb)

        self.nolp_chk = QCheckBox("Disallow lonely base pairs (--noLP)", tab_thermo)
        self.nogu_chk = QCheckBox("Disallow GU base pairs (--noGU)", tab_thermo)
        self.noclosing_gu_chk = QCheckBox("Disallow closing GU pairs (--noClosingGU)", tab_thermo)
        self.notetra_chk = QCheckBox("Disable special tetraloop energies (--noTetra)", tab_thermo)
        self.gquad_chk = QCheckBox("Incorporate G-quadruplexes (-g)", tab_thermo)
        thermo_form.addRow("", self.nolp_chk)
        thermo_form.addRow("", self.nogu_chk)
        thermo_form.addRow("", self.noclosing_gu_chk)
        thermo_form.addRow("", self.notetra_chk)
        thermo_form.addRow("", self.gquad_chk)

        param_row = QHBoxLayout()
        self.param_file_edit = QLineEdit("", tab_thermo)
        self.param_file_edit.setPlaceholderText("Optional energy parameter file (-P)")
        btn_param_browse = QPushButton("Browse...", tab_thermo)
        btn_param_browse.clicked.connect(self._browse_param_file)
        param_row.addWidget(self.param_file_edit, stretch=1)
        param_row.addWidget(btn_param_browse)
        thermo_form.addRow("Param File (-P):", param_row)

        self.cfactor_sb = QDoubleSpinBox(tab_thermo)
        self.cfactor_sb.setRange(0.0, 10.0)
        self.cfactor_sb.setSingleStep(0.1)
        self.cfactor_sb.setValue(1.0)
        self.nfactor_sb = QDoubleSpinBox(tab_thermo)
        self.nfactor_sb.setRange(0.0, 10.0)
        self.nfactor_sb.setSingleStep(0.1)
        self.nfactor_sb.setValue(1.0)
        self.ribosum_chk = QCheckBox("RIBOSUM scoring (--ribosum_scoring)", tab_thermo)
        self.alifold_old_chk = QCheckBox("Legacy alifold scoring (--old)", tab_thermo)
        thermo_form.addRow("Alifold cfactor:", self.cfactor_sb)
        thermo_form.addRow("Alifold nfactor:", self.nfactor_sb)
        thermo_form.addRow("", self.ribosum_chk)
        thermo_form.addRow("", self.alifold_old_chk)
        self.param_tabs.addTab(tab_thermo, "Thermo")

        # Tab 3: Algorithms & Output
        tab_algo = QWidget(self.param_tabs)
        algo_form = QFormLayout(tab_algo)

        self.pf_chk = QCheckBox("Partition function & centroid (-p)", tab_algo)
        self.pf_chk.setChecked(True)
        self.mea_chk = QCheckBox("Compute MEA structure (--MEA)", tab_algo)
        self.mea_gamma_sb = QDoubleSpinBox(tab_algo)
        self.mea_gamma_sb.setRange(0.01, 20.0)
        self.mea_gamma_sb.setSingleStep(0.25)
        self.mea_gamma_sb.setValue(1.0)
        self.beta_scale_sb = QDoubleSpinBox(tab_algo)
        self.beta_scale_sb.setRange(0.1, 10.0)
        self.beta_scale_sb.setSingleStep(0.1)
        self.beta_scale_sb.setValue(1.0)

        self.cofold_all_pf_chk = QCheckBox("Compute all dimer/monomer PFs (-a)", tab_algo)
        self.cofold_conc_chk = QCheckBox("Compute equilibrium concentrations (-c)", tab_algo)

        self.layout_cb = QComboBox(tab_algo)
        for layout_id, layout_label in RNAPLOT_LAYOUTS:
            self.layout_cb.addItem(f"{layout_id} — {layout_label}", layout_id)
        self.svg_chk = QCheckBox("Plot 2D structure with RNAplot (SVG)", tab_algo)
        self.svg_chk.setChecked(True)

        algo_form.addRow("", self.pf_chk)
        algo_form.addRow("", self.mea_chk)
        algo_form.addRow("MEA Gamma:", self.mea_gamma_sb)
        algo_form.addRow("Beta Scale:", self.beta_scale_sb)
        algo_form.addRow("", self.cofold_all_pf_chk)
        algo_form.addRow("", self.cofold_conc_chk)
        algo_form.addRow("RNAplot Layout (-t):", self.layout_cb)
        algo_form.addRow("", self.svg_chk)
        self.param_tabs.addTab(tab_algo, "Algo / Plot")

        # Tab 4: Constraints & Advanced
        tab_adv = QWidget(self.param_tabs)
        adv_form = QFormLayout(tab_adv)

        self.constraint_edit = QLineEdit("", tab_adv)
        self.constraint_edit.setPlaceholderText("Optional dot-bracket constraint (-C), e.g. ...(((...)))...")
        self.enforce_constraint_chk = QCheckBox("Enforce hard constraints (--enforceConstraint)", tab_adv)
        self.extra_args_edit = QLineEdit("", tab_adv)
        self.extra_args_edit.setPlaceholderText("Optional extra CLI flags, e.g. --noconv --partfunc=2")

        self.cmd_preview_edit = QPlainTextEdit(tab_adv)
        self.cmd_preview_edit.setReadOnly(True)
        self.cmd_preview_edit.setMaximumHeight(74)
        self.cmd_preview_edit.setFont(QFont(self._prefs.font_family or "Courier New", 9))

        adv_form.addRow("Constraint (-C):", self.constraint_edit)
        adv_form.addRow("", self.enforce_constraint_chk)
        adv_form.addRow("Extra CLI Flags:", self.extra_args_edit)
        adv_form.addRow("Command Preview:", self.cmd_preview_edit)
        self.param_tabs.addTab(tab_adv, "Advanced")

        btn_row = QHBoxLayout()
        self.run_btn = QPushButton("Run Folding", left)
        self.run_btn.clicked.connect(self.run_folding)
        self.cancel_btn = QPushButton("Cancel", left)
        self.cancel_btn.setEnabled(False)
        self.cancel_btn.clicked.connect(self._cancel_folding)
        self.reset_btn = QPushButton("Reset Defaults", left)
        self.reset_btn.clicked.connect(self.reset_defaults)
        btn_row.addWidget(self.run_btn)
        btn_row.addWidget(self.cancel_btn)
        btn_row.addWidget(self.reset_btn)
        left_layout.addLayout(btn_row)

        self._status_lbl = QLabel("Ready.", left)
        self._status_lbl.setWordWrap(True)
        left_layout.addWidget(self._status_lbl)

        # --- Right panel: results tabs ---
        self.tabs = QTabWidget(splitter)

        # Tab 1: 2D Structure View
        tab_svg = QWidget(self.tabs)
        svg_layout = QVBoxLayout(tab_svg)
        svg_tb = QHBoxLayout()
        self.plot_struct_cb = QComboBox(tab_svg)
        self.plot_struct_cb.addItem("MFE Structure", "mfe")
        self.plot_struct_cb.setEnabled(False)
        svg_tb.addWidget(self.plot_struct_cb)

        self.replot_btn = QPushButton("Re-plot (RNAplot)", tab_svg)
        self.replot_btn.setEnabled(False)
        self.replot_btn.setToolTip("Re-render the selected structure using ViennaRNA RNAplot and the chosen layout")
        self.replot_btn.clicked.connect(self.replot_with_rnaplot)
        svg_tb.addWidget(self.replot_btn)

        btn_zin = QPushButton("Zoom +", tab_svg)
        btn_zout = QPushButton("Zoom -", tab_svg)
        btn_zreset = QPushButton("Reset Zoom", tab_svg)
        btn_exp_svg = QPushButton("Export SVG...", tab_svg)
        btn_exp_png = QPushButton("Export PNG...", tab_svg)
        btn_zin.clicked.connect(lambda: self._adjust_zoom(1.25))
        btn_zout.clicked.connect(lambda: self._adjust_zoom(0.8))
        btn_zreset.clicked.connect(lambda: self._preview.set_zoom(1.0))
        btn_exp_svg.clicked.connect(self._export_svg)
        btn_exp_png.clicked.connect(self._export_png)
        for b in (btn_zin, btn_zout, btn_zreset, btn_exp_svg, btn_exp_png):
            svg_tb.addWidget(b)
        svg_tb.addStretch(1)
        svg_layout.addLayout(svg_tb)

        self._scroll = QScrollArea(tab_svg)
        self._scroll.setWidgetResizable(False)
        self._preview = _StructurePreviewWidget(self._scroll)
        self._scroll.setWidget(self._preview)
        svg_layout.addWidget(self._scroll, stretch=1)
        self.tabs.addTab(tab_svg, "2D Structure")

        # Tab 2: Dot-Bracket & Metrics
        tab_db = QWidget(self.tabs)
        db_layout = QVBoxLayout(tab_db)
        self._metrics_lbl = QLabel("No results yet.", tab_db)
        self._metrics_lbl.setWordWrap(True)
        db_layout.addWidget(self._metrics_lbl)

        self._dot_edit = QPlainTextEdit(tab_db)
        self._dot_edit.setReadOnly(True)
        mono = QFont(self._prefs.font_family or "Courier New", 10)
        self._dot_edit.setFont(mono)
        db_layout.addWidget(self._dot_edit, stretch=1)

        copy_row = QHBoxLayout()
        btn_copy_db = QPushButton("Copy Dot-Bracket", tab_db)
        btn_copy_db.clicked.connect(self._copy_dot_bracket)
        copy_row.addWidget(btn_copy_db)
        copy_row.addStretch(1)
        db_layout.addLayout(copy_row)
        self.tabs.addTab(tab_db, "Dot-Bracket & Metrics")

        # Tab 3: Base Pairs & Stems
        tab_bp = QWidget(self.tabs)
        bp_layout = QVBoxLayout(tab_bp)
        self._bp_table = QTableWidget(0, 5, tab_bp)
        self._bp_table.setHorizontalHeaderLabels(["5' Pos", "5' Base", "3' Pos", "3' Base", "Pair Type"])
        self._bp_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self._bp_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        bp_layout.addWidget(self._bp_table, stretch=1)

        ann_row = QHBoxLayout()
        self._ann_btn = QPushButton("Annotate Predicted Stems on Sequence", tab_bp)
        self._ann_btn.setEnabled(False)
        self._ann_btn.clicked.connect(self._annotate_stems)
        ann_row.addWidget(self._ann_btn)
        ann_row.addStretch(1)
        bp_layout.addLayout(ann_row)
        self.tabs.addTab(tab_bp, "Base Pairs")

        splitter.setSizes([360, 620])
        for sig in (
            self.mode_cb.currentIndexChanged,
            self.temp_sb.valueChanged,
            self.salt_sb.valueChanged,
            self.circ_chk.toggled,
            self.dangle_cb.currentIndexChanged,
            self.max_bp_span_sb.valueChanged,
            self.nolp_chk.toggled,
            self.nogu_chk.toggled,
            self.noclosing_gu_chk.toggled,
            self.notetra_chk.toggled,
            self.gquad_chk.toggled,
            self.param_file_edit.textChanged,
            self.cfactor_sb.valueChanged,
            self.nfactor_sb.valueChanged,
            self.ribosum_chk.toggled,
            self.alifold_old_chk.toggled,
            self.pf_chk.toggled,
            self.mea_chk.toggled,
            self.mea_gamma_sb.valueChanged,
            self.beta_scale_sb.valueChanged,
            self.cofold_all_pf_chk.toggled,
            self.cofold_conc_chk.toggled,
            self.constraint_edit.textChanged,
            self.enforce_constraint_chk.toggled,
            self.extra_args_edit.textChanged,
        ):
            sig.connect(self._update_command_preview)

        self._on_mode_changed()
        self._sync_topology_checkbox()
        self._refresh_installation_banner()
        self._update_command_preview()

    def _refresh_installation_banner(self) -> None:
        cfg = self._prefs.get_tool_path("viennarna")
        found = detect_viennarna_installation(cfg)
        rnafold = found.get("RNAfold")
        if rnafold:
            ver = get_viennarna_version(rnafold)
            avail = ", ".join(k for k, v in found.items() if v)
            ver_tag = f" ({ver})" if ver else ""
            self._install_lbl.setText(f"ViennaRNA detected{ver_tag}: {avail}")
            self._install_lbl.setStyleSheet("color: #2e7d32; font-weight: bold;")
        else:
            self._install_lbl.setText(
                "ViennaRNA not detected. Install the ViennaRNA Package and set its path in "
                "Edit -> Preferences -> External Tools & APIs -> viennarna."
            )
            self._install_lbl.setStyleSheet("color: #c62828; font-weight: bold;")

    def _open_prefs_or_refresh(self) -> None:
        if self._on_open_preferences is not None:
            self._on_open_preferences()
        self._refresh_installation_banner()

    def _on_mode_changed(self) -> None:
        mode = str(self.mode_cb.currentData() or "fold")
        self._seq1_label.setVisible(mode in ("fold", "cofold"))
        self.seq1_cb.setVisible(mode in ("fold", "cofold"))
        self._seq2_label.setVisible(mode == "cofold")
        self.seq2_cb.setVisible(mode == "cofold")
        self.circ_chk.setEnabled(mode in ("fold", "alifold"))
        self.gquad_chk.setEnabled(mode == "fold")
        self.max_bp_span_sb.setEnabled(mode in ("fold", "alifold"))
        self.mea_chk.setEnabled(mode in ("fold", "alifold"))
        self.mea_gamma_sb.setEnabled(mode in ("fold", "alifold"))
        self.cfactor_sb.setEnabled(mode == "alifold")
        self.nfactor_sb.setEnabled(mode == "alifold")
        self.ribosum_chk.setEnabled(mode == "alifold")
        self.alifold_old_chk.setEnabled(mode == "alifold")
        self.cofold_all_pf_chk.setEnabled(mode == "cofold")
        self.cofold_conc_chk.setEnabled(mode == "cofold")
        self.constraint_edit.setEnabled(mode in ("fold", "cofold"))
        self.enforce_constraint_chk.setEnabled(mode in ("fold", "cofold"))
        self._update_command_preview()

    def _browse_param_file(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Select ViennaRNA Energy Parameter File", "", "Parameter Files (*.par);;All Files (*)"
        )
        if path:
            self.param_file_edit.setText(path)

    def build_options(self) -> RnaFoldOptions:
        return RnaFoldOptions(
            mode=str(self.mode_cb.currentData() or "fold"),
            temperature=float(self.temp_sb.value()),
            circular=bool(self.circ_chk.isChecked()),
            salt=float(self.salt_sb.value()),
            dangle=int(self.dangle_cb.currentData() if self.dangle_cb.currentData() is not None else 2),
            no_lonely_pairs=bool(self.nolp_chk.isChecked()),
            no_gu=bool(self.nogu_chk.isChecked()),
            no_closing_gu=bool(self.noclosing_gu_chk.isChecked()),
            no_tetra=bool(self.notetra_chk.isChecked()),
            gquad=bool(self.gquad_chk.isChecked()),
            max_bp_span=int(self.max_bp_span_sb.value()),
            param_file=self.param_file_edit.text().strip(),
            alifold_cfactor=float(self.cfactor_sb.value()),
            alifold_nfactor=float(self.nfactor_sb.value()),
            alifold_ribosum=bool(self.ribosum_chk.isChecked()),
            alifold_old=bool(self.alifold_old_chk.isChecked()),
            partition_function=bool(self.pf_chk.isChecked()),
            mea=bool(self.mea_chk.isChecked()),
            mea_gamma=float(self.mea_gamma_sb.value()),
            beta_scale=float(self.beta_scale_sb.value()),
            cofold_all_pf=bool(self.cofold_all_pf_chk.isChecked()),
            cofold_concentrations=bool(self.cofold_conc_chk.isChecked()),
            generate_svg=bool(self.svg_chk.isChecked()),
            layout_type=int(self.layout_cb.currentData() if self.layout_cb.currentData() is not None else 1),
            constraint=self.constraint_edit.text().strip(),
            enforce_constraint=bool(self.enforce_constraint_chk.isChecked()),
            extra_args=self.extra_args_edit.text().strip(),
        )

    def reset_defaults(self) -> None:
        self.temp_sb.setValue(37.0)
        self.salt_sb.setValue(1.021)
        self.dangle_cb.setCurrentIndex(0)
        self.max_bp_span_sb.setValue(-1)
        self.nolp_chk.setChecked(False)
        self.nogu_chk.setChecked(False)
        self.noclosing_gu_chk.setChecked(False)
        self.notetra_chk.setChecked(False)
        self.gquad_chk.setChecked(False)
        self.param_file_edit.clear()
        self.cfactor_sb.setValue(1.0)
        self.nfactor_sb.setValue(1.0)
        self.ribosum_chk.setChecked(False)
        self.alifold_old_chk.setChecked(False)
        self.pf_chk.setChecked(True)
        self.mea_chk.setChecked(False)
        self.mea_gamma_sb.setValue(1.0)
        self.beta_scale_sb.setValue(1.0)
        self.cofold_all_pf_chk.setChecked(False)
        self.cofold_conc_chk.setChecked(False)
        self.layout_cb.setCurrentIndex(0)
        self.svg_chk.setChecked(True)
        self.constraint_edit.clear()
        self.enforce_constraint_chk.setChecked(False)
        self.extra_args_edit.clear()
        self._sync_topology_checkbox()
        self._update_command_preview()

    def _update_command_preview(self) -> None:
        cmd = self.build_options().build_cli_args()
        self.cmd_preview_edit.setPlainText(" ".join(cmd))

    def _sync_topology_checkbox(self) -> None:
        idx = self.seq1_cb.currentData()
        if isinstance(idx, int) and 0 <= idx < len(self._records):
            self.circ_chk.setChecked(getattr(self._records[idx], "topology", "linear") == "circular")

    def _adjust_zoom(self, factor: float) -> None:
        self._preview.set_zoom(self._preview._zoom * factor)

    def run_folding(self) -> None:
        if self._worker is not None and self._worker.isRunning():
            return

        mode = str(self.mode_cb.currentData() or "fold")
        if mode == "alifold":
            if len(self._records) < 2:
                QMessageBox.warning(self, "RNAalifold", "Need at least 2 aligned sequences for RNAalifold.")
                return
            recs = list(self._records)
            target_idx = 0
        elif mode == "cofold":
            if len(self._records) < 2:
                QMessageBox.warning(self, "RNAcofold", "Need at least 2 sequences for RNAcofold.")
                return
            i1 = int(self.seq1_cb.currentData() or 0)
            i2 = int(self.seq2_cb.currentData() or 1)
            recs = [self._records[i1], self._records[i2]]
            target_idx = 0
        else:
            if not self._records:
                QMessageBox.warning(self, "RNAfold", "No sequence available to fold.")
                return
            target_idx = int(self.seq1_cb.currentData() or 0)
            recs = [self._records[target_idx]]
            target_idx = 0

        spec = ToolJobSpec(
            tool_id="viennarna",
            records=recs,
            target_record_index=target_idx,
            params=self.build_options().to_params(),
        )

        self.run_btn.setEnabled(False)
        self.cancel_btn.setEnabled(True)
        self._status_lbl.setText("Running ViennaRNA...")

        self._worker = _ViennaRnaWorker(spec, self._prefs, parent=self)
        self._worker.progress.connect(self._status_lbl.setText)
        self._worker.finished_ok.connect(self._on_finished)
        self._worker.failed.connect(self._on_failed)
        self._worker.start()

    def _cancel_folding(self) -> None:
        if self._worker is not None and self._worker.isRunning():
            self._worker.cancel()
            self._status_lbl.setText("Cancelling...")

    def _on_finished(self, result: ToolJobResult) -> None:
        self.run_btn.setEnabled(True)
        self.cancel_btn.setEnabled(False)
        self._status_lbl.setText(result.summary)

        out: RnaFoldOutput | None = result.metadata.get("rna_output")
        self._last_output = out
        self._preview.set_result(out)

        if out is None:
            return

        parts = [f"<b>MFE:</b> {out.mfe_kcal_mol:.2f} kcal/mol" if out.mfe_kcal_mol is not None else "<b>MFE:</b> n/a"]
        if out.ensemble_kcal_mol is not None:
            parts.append(f"<b>Ensemble ΔG:</b> {out.ensemble_kcal_mol:.2f} kcal/mol")
        if out.centroid_kcal_mol is not None:
            parts.append(f"<b>Centroid ΔG:</b> {out.centroid_kcal_mol:.2f} kcal/mol")
        if out.mfe_frequency is not None:
            parts.append(f"<b>MFE Freq:</b> {out.mfe_frequency:.4g}")
        if out.ensemble_diversity is not None:
            parts.append(f"<b>Diversity:</b> {out.ensemble_diversity:.2f}")
        parts.append(f"<b>Pairs:</b> {len(out.base_pairs)} ({len(out.stems)} stems)")
        self._metrics_lbl.setText(" &nbsp;|&nbsp; ".join(parts))

        lines = [
            f"Sequence:  {out.sequence}",
            f"MFE:       {out.mfe_structure}",
        ]
        if out.centroid_structure:
            lines.append(f"Centroid:  {out.centroid_structure}")
        if out.ensemble_structure:
            lines.append(f"Ensemble:  {out.ensemble_structure}")
        self._dot_edit.setPlainText("\n".join(lines))

        self._bp_table.setRowCount(len(out.base_pairs))
        for r_idx, bp in enumerate(out.base_pairs):
            vals = (str(bp.i), bp.base_i, str(bp.j), bp.base_j, bp.pair_type)
            for c_idx, val in enumerate(vals):
                self._bp_table.setItem(r_idx, c_idx, QTableWidgetItem(val))

        self.plot_struct_cb.blockSignals(True)
        self.plot_struct_cb.clear()
        self.plot_struct_cb.addItem("MFE Structure", "mfe")
        if out.centroid_structure:
            self.plot_struct_cb.addItem("Centroid Structure", "centroid")
        self.plot_struct_cb.setEnabled(True)
        self.plot_struct_cb.blockSignals(False)
        self.replot_btn.setEnabled(True)

        if out.rnaplot_error:
            self._status_lbl.setText(f"{result.summary} (RNAplot note: {out.rnaplot_error})")

        can_annotate = (
            self._on_annotate_record is not None
            and out.mode == "fold"
            and bool(out.stems)
        )
        self._ann_btn.setEnabled(can_annotate)

    def replot_with_rnaplot(self) -> None:
        if self._last_output is None:
            return
        if self._plot_worker is not None and self._plot_worker.isRunning():
            return
        kind = str(self.plot_struct_cb.currentData() or "mfe")
        struct = (
            self._last_output.centroid_structure
            if (kind == "centroid" and self._last_output.centroid_structure)
            else self._last_output.mfe_structure
        )
        layout_id = int(self.layout_cb.currentData() if self.layout_cb.currentData() is not None else 1)
        self.replot_btn.setEnabled(False)
        self._status_lbl.setText(f"Plotting {kind.upper()} structure with RNAplot (-t {layout_id})...")

        self._plot_worker = _RnaPlotWorker(
            sequence=self._last_output.sequence,
            structure=struct,
            preferences=self._prefs,
            layout_type=layout_id,
            structure_kind=kind,
            parent=self,
        )
        self._plot_worker.finished_ok.connect(self._on_replot_finished)
        self._plot_worker.failed.connect(self._on_replot_failed)
        self._plot_worker.start()

    def _on_replot_finished(
        self,
        svg: str,
        exe: str,
        err: str,
        layout_id: int,
        kind: str,
    ) -> None:
        self.replot_btn.setEnabled(True)
        if self._last_output is None:
            return
        self._last_output.svg_content = svg
        self._last_output.rnaplot_path = exe
        self._last_output.rnaplot_error = err
        self._last_output.plot_layout = layout_id
        self._last_output.plot_structure_kind = kind
        self._preview.set_result(self._last_output)
        if err:
            self._status_lbl.setText(f"RNAplot error: {err}")
        else:
            self._status_lbl.setText(f"Plotted {kind.upper()} structure with RNAplot (-t {layout_id}).")

    def _on_replot_failed(self, msg: str) -> None:
        self.replot_btn.setEnabled(True)
        self._status_lbl.setText(f"RNAplot error: {msg}")

    def _on_failed(self, msg: str) -> None:
        self.run_btn.setEnabled(True)
        self.cancel_btn.setEnabled(False)
        self._status_lbl.setText(f"Error: {msg}")
        QMessageBox.critical(self, "ViennaRNA Error", msg)

    def _copy_dot_bracket(self) -> None:
        if self._last_output is None:
            return
        text = f"{self._last_output.sequence}\n{self._last_output.mfe_structure}"
        cb = QApplication.clipboard()
        if cb is not None:
            cb.setText(text)
            self._status_lbl.setText("Copied sequence and MFE dot-bracket to clipboard.")

    def _export_svg(self) -> None:
        if self._last_output is None or not self._last_output.svg_content:
            QMessageBox.information(self, "Export SVG", "No RNAplot SVG is available to export.")
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export 2D RNA Structure (SVG)", "rna_structure.svg", "SVG Files (*.svg)")
        if path:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(self._last_output.svg_content)
            self._status_lbl.setText(f"Saved SVG to {path}")

    def _export_png(self) -> None:
        if self._last_output is None:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export 2D RNA Structure (PNG)", "rna_structure.png", "PNG Images (*.png)")
        if path:
            img = self._preview.render_to_image()
            img.save(path, "PNG")
            self._status_lbl.setText(f"Saved PNG to {path}")

    def _annotate_stems(self) -> None:
        if self._last_output is None or self._on_annotate_record is None:
            return
        anns = stems_to_annotations(self._last_output.stems)
        if not anns:
            return
        rec_idx = int(self.seq1_cb.currentData() or 0)
        self._on_annotate_record(rec_idx, anns)
        self._status_lbl.setText(f"Added {len(anns)} stem arm annotation(s) to sequence.")
