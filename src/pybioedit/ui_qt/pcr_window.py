"""PySide6 Unified Virtual PCR & Gel Simulation Window (Plan 001 Milestone M3).

Supports five bench PCR workflows in a single mode-switched window:
1. Simple PCR
2. Nested PCR
3. Genotyping (Multi-Sample: Sample Templates, Samples, and Primer Sets)
4. Overlap Extension (SOE) PCR
5. Spliced / Exon & cDNA PCR (annotated genomic transcripts and/or cDNA collections)
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Callable, Sequence

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QAction, QBrush, QColor, QFont, QGuiApplication
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QSplitter,
    QStackedWidget,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QToolBar,
    QVBoxLayout,
    QWidget,
)

from ..config.preferences import UserPreferences, load_preferences
from ..io.alignment_io import parse_sequences
from ..io.gel_export import render_gel_svg
from ..io.registry import read_sequence_file
from ..models import (
    GelLane,
    GelSimulationConfig,
    GenotypingSample,
    PcrAmplicon,
    Primer,
    PrimerSet,
    SequenceRecord,
    amplicons_to_gel_lanes,
    build_standard_genotyping_samples,
    clean_dna_sequence,
    extract_primer_sets_from_annotations,
    extract_primers_from_annotations,
    extract_spliced_isoforms,
    get_all_ladders,
    primer_from_record,
    reverse_complement,
    simulate_genotyping_pcr,
    simulate_nested_pcr,
    simulate_overlap_pcr,
    simulate_pcr_reaction,
    simulate_simple_pcr,
    simulate_spliced_pcr,
)
from .gel_canvas import QtCustomLadderDialog, QtGelCanvas
from .icons import get_qicon
from .pcr_widgets import (
    _QtEditSampleDialog,
    _QtPasteFastaDialog,
    _QtPastePrimersDialog,
    _QtPrimerSetManagerWidget,
    _QtPrimerTableWidget,
    _QtSelectRecordsDialog,
    parse_primers_text,
)

PCR_WORKFLOW_MODES: tuple[tuple[str, str], ...] = (
    ("simple", "Simple PCR"),
    ("nested", "Nested PCR"),
    ("genotyping", "Genotyping (Multi-Sample)"),
    ("overlap", "Overlap Extension (SOE) PCR"),
    ("spliced", "Spliced / Exon & cDNA PCR"),
)


class QtVirtualPcrWindow(QMainWindow):
    """Unified Virtual PCR & Gel Electrophoresis Simulator window (Plan 001)."""

    def __init__(
        self,
        records: Sequence[SequenceRecord] = (),
        open_window_records: Sequence[SequenceRecord] | None = None,
        initial_record_idx: int = 0,
        on_open_records: Callable[[list[SequenceRecord], str | None], None] | None = None,
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.template_pool: list[SequenceRecord] = [r.clone() for r in records]
        self._open_window_records: list[SequenceRecord] = (
            [r.clone() for r in open_window_records]
            if open_window_records is not None
            else [r.clone() for r in self.template_pool]
        )
        self._initial_idx = (
            max(0, min(len(self.template_pool) - 1, initial_record_idx))
            if self.template_pool
            else 0
        )
        self._on_open_records = on_open_records
        self.preferences = preferences or load_preferences()
        self._icon_actions: list[tuple[str, QAction]] = []

        self._ladders = get_all_ladders()
        self.gel_config = GelSimulationConfig()
        self._last_lanes: list[GelLane] = []
        self._table_amplicons: list[tuple[str, str, PcrAmplicon]] = []
        self._last_overlap_fused: list[SequenceRecord] = []

        # Genotyping sample state (D3)
        self._geno_samples: list[GenotypingSample] = []

        self._build_toolbar()
        self._build_ui()
        self._populate_template_widgets()

        # Pre-seed primer sets from initial template annotations if available
        if self.template_pool:
            init_rec = self.template_pool[self._initial_idx]
            ann_sets = extract_primer_sets_from_annotations(init_rec, default_set_name="Set 1")
            if ann_sets:
                self.simple_primer_sets.set_primer_sets(ann_sets)
                self.spliced_primer_sets.set_primer_sets(ann_sets)
                geno_seed = [
                    (f"Assay {i}" if ps.name == f"Set {i}" else ps.name, list(ps.primers))
                    for i, ps in enumerate(ann_sets, start=1)
                ]
                self.geno_primer_sets.set_primer_sets(geno_seed)
            if len(self.template_pool) >= 2:
                self._geno_samples = build_standard_genotyping_samples(
                    [r.name for r in self.template_pool[:3]], include_ntc=True
                )
                self._refresh_geno_samples_table()

        self.run_simulation()
        self.setWindowTitle("PyBioEdit — Virtual PCR & Gel Simulator")
        self.resize(1220, 780)

    # ------------------------------------------------------------------
    # Toolbar & Layout Construction
    # ------------------------------------------------------------------
    def _build_toolbar(self) -> None:
        tb = QToolBar("Virtual PCR Toolbar", self)
        tb.setIconSize(QSize(18, 18))
        self.addToolBar(tb)

        tb.addWidget(QLabel(" Workflow:", tb))
        self.mode_cb = QComboBox(tb)
        for key, label in PCR_WORKFLOW_MODES:
            self.mode_cb.addItem(label, key)
        self.mode_cb.currentIndexChanged.connect(self._on_mode_changed)
        tb.addWidget(self.mode_cb)

        tb.addSeparator()
        tb.addWidget(QLabel(" Ladder:", tb))
        self.ladder_cb = QComboBox(tb)
        self._populate_ladder_combo()
        self.ladder_cb.currentTextChanged.connect(lambda _t: self.run_simulation())
        tb.addWidget(self.ladder_cb)

        lad_mgr_btn = QPushButton("...", tb)
        lad_mgr_btn.setMaximumWidth(28)
        lad_mgr_btn.setToolTip("Manage / Add Custom Size Standards")
        lad_mgr_btn.clicked.connect(self.open_ladder_manager)
        tb.addWidget(lad_mgr_btn)

        tb.addWidget(QLabel(" Gel %:", tb))
        self.conc_sb = QDoubleSpinBox(tb)
        self.conc_sb.setRange(0.5, 3.0)
        self.conc_sb.setSingleStep(0.1)
        self.conc_sb.setDecimals(1)
        self.conc_sb.setValue(1.0)
        self.conc_sb.setSuffix("%")
        self.conc_sb.valueChanged.connect(lambda _v: self._refresh_gel_style())
        tb.addWidget(self.conc_sb)

        self.dark_gel_chk = QCheckBox("Dark UV", tb)
        self.dark_gel_chk.setChecked(True)
        self.dark_gel_chk.toggled.connect(lambda _v: self._refresh_gel_style())
        tb.addWidget(self.dark_gel_chk)

        self.labels_chk = QCheckBox("Labels", tb)
        self.labels_chk.setChecked(True)
        self.labels_chk.toggled.connect(lambda _v: self._refresh_gel_style())
        tb.addWidget(self.labels_chk)

        tb.addSeparator()
        run_act = QAction(
            get_qicon("seq.primers", theme_name=self.preferences.ui_theme),
            "Run PCR",
            self,
        )
        run_act.triggered.connect(self.run_simulation)
        self._icon_actions.append(("seq.primers", run_act))
        tb.addAction(run_act)

        exp_svg = QAction(
            get_qicon("file.export", theme_name=self.preferences.ui_theme),
            "Export Gel SVG...",
            self,
        )
        exp_svg.triggered.connect(self.export_gel_svg)
        self._icon_actions.append(("file.export", exp_svg))
        tb.addAction(exp_svg)

        exp_png = QAction(
            get_qicon("file.export", theme_name=self.preferences.ui_theme),
            "Export Gel PNG...",
            self,
        )
        exp_png.triggered.connect(self.export_gel_png)
        self._icon_actions.append(("file.export", exp_png))
        tb.addAction(exp_png)

        exp_csv = QAction(
            get_qicon("file.save", theme_name=self.preferences.ui_theme),
            "Export Table CSV...",
            self,
        )
        exp_csv.triggered.connect(self.export_table_csv)
        self._icon_actions.append(("file.save", exp_csv))
        tb.addAction(exp_csv)

    def _build_ui(self) -> None:
        central = QWidget(self)
        self.setCentralWidget(central)
        root = QVBoxLayout(central)
        root.setContentsMargins(6, 6, 6, 6)

        main_split = QSplitter(Qt.Orientation.Horizontal, central)
        root.addWidget(main_split, stretch=1)

        # ---- Left panel: Compact 2-tab Setup / Parameters + Run button ----
        left_widget = QWidget(main_split)
        left_widget.setMinimumWidth(340)
        left_lay = QVBoxLayout(left_widget)
        left_lay.setContentsMargins(0, 0, 4, 0)
        left_lay.setSpacing(6)

        self.left_tabs = QTabWidget(left_widget)

        # Tab 1: Setup (mode-specific Templates & Primer Sets)
        setup_tab = QWidget(self.left_tabs)
        setup_lay = QVBoxLayout(setup_tab)
        setup_lay.setContentsMargins(4, 4, 4, 4)
        setup_lay.setSpacing(4)
        self.mode_stack = QStackedWidget(setup_tab)
        self.mode_stack.addWidget(self._build_simple_page())
        self.mode_stack.addWidget(self._build_nested_page())
        self.mode_stack.addWidget(self._build_genotyping_page())
        self.mode_stack.addWidget(self._build_overlap_page())
        self.mode_stack.addWidget(self._build_spliced_page())
        setup_lay.addWidget(self.mode_stack, stretch=1)
        self.left_tabs.addTab(setup_tab, "Setup")

        # Tab 2: Parameters (shared binding specificity & gel resolution)
        params_tab = self._build_parameters_tab()
        self.left_tabs.addTab(params_tab, "Parameters")

        left_lay.addWidget(self.left_tabs, stretch=1)

        self.param_summary_lbl = QLabel("", left_widget)
        self.param_summary_lbl.setStyleSheet("color: gray; font-size: 11px;")
        self._update_param_summary()
        left_lay.addWidget(self.param_summary_lbl)

        run_btn = QPushButton("Run Virtual PCR", left_widget)
        run_btn.setStyleSheet("font-weight: bold; padding: 6px;")
        run_btn.clicked.connect(self.run_simulation)
        left_lay.addWidget(run_btn)

        main_split.addWidget(left_widget)

        # ---- Right panel: Live QtGelCanvas + Amplicons Table ----
        right_split = QSplitter(Qt.Orientation.Vertical, main_split)

        self.gel_canvas = QtGelCanvas(parent=right_split)
        self.gel_canvas.band_selected.connect(self._on_gel_band_selected)
        right_split.addWidget(self.gel_canvas)

        table_container = QWidget(right_split)
        tlay = QVBoxLayout(table_container)
        tlay.setContentsMargins(0, 4, 0, 0)
        tlay.setSpacing(4)

        self.amplicon_table = QTableWidget(0, 7, table_container)
        self.amplicon_table.setHorizontalHeaderLabels(
            ["Lane", "Group / Assay", "Amplicon", "Size (bp)", "Primers", "Binding Coords", "Notes / Warnings"]
        )
        self.amplicon_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.amplicon_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        thdr = self.amplicon_table.horizontalHeader()
        thdr.setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        thdr.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        thdr.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        thdr.setSectionResizeMode(3, QHeaderView.ResizeMode.ResizeToContents)
        thdr.setSectionResizeMode(4, QHeaderView.ResizeMode.ResizeToContents)
        thdr.setSectionResizeMode(5, QHeaderView.ResizeMode.ResizeToContents)
        thdr.setSectionResizeMode(6, QHeaderView.ResizeMode.Stretch)
        tlay.addWidget(self.amplicon_table, stretch=1)

        act_row = QHBoxLayout()
        self.open_amp_btn = QPushButton("Open Selected Amplicon in PyBioEdit", table_container)
        self.open_amp_btn.clicked.connect(self.open_selected_amplicons)
        act_row.addWidget(self.open_amp_btn)

        copy_btn = QPushButton("Copy Selected FASTA", table_container)
        copy_btn.clicked.connect(self.copy_selected_fasta)
        act_row.addWidget(copy_btn)

        act_row.addStretch(1)
        self.summary_lbl = QLabel("Ready", table_container)
        act_row.addWidget(self.summary_lbl)
        tlay.addLayout(act_row)

        right_split.addWidget(table_container)
        right_split.setSizes([440, 260])

        main_split.addWidget(right_split)
        main_split.setSizes([390, 830])

    def _build_parameters_tab(self) -> QWidget:
        tab = QWidget(self)
        lay = QVBoxLayout(tab)
        lay.setContentsMargins(6, 8, 6, 6)
        lay.setSpacing(10)

        bind_box = QGroupBox("Primer Binding & Amplification", tab)
        bform = QFormLayout(bind_box)
        bform.setSpacing(8)

        self.min_3prime_sb = QSpinBox(bind_box)
        self.min_3prime_sb.setRange(6, 30)
        self.min_3prime_sb.setValue(12)
        self.min_3prime_sb.setSuffix(" bp")
        self.min_3prime_sb.setToolTip("Exact 3'-end anchor length required for primer binding.")
        self.min_3prime_sb.valueChanged.connect(lambda _v: self._update_param_summary())
        bform.addRow("Min 3' anchor match:", self.min_3prime_sb)

        self.max_mm_sb = QSpinBox(bind_box)
        self.max_mm_sb.setRange(0, 6)
        self.max_mm_sb.setValue(2)
        self.max_mm_sb.setToolTip("Maximum total mismatches allowed in the bound primer region.")
        self.max_mm_sb.valueChanged.connect(lambda _v: self._update_param_summary())
        bform.addRow("Max mismatches:", self.max_mm_sb)

        self.max_amp_sb = QSpinBox(bind_box)
        self.max_amp_sb.setRange(100, 50000)
        self.max_amp_sb.setSingleStep(500)
        self.max_amp_sb.setValue(15000)
        self.max_amp_sb.setSuffix(" bp")
        self.max_amp_sb.setToolTip("Upper size limit for predicted PCR products.")
        self.max_amp_sb.valueChanged.connect(lambda _v: self._update_param_summary())
        bform.addRow("Max product length:", self.max_amp_sb)
        lay.addWidget(bind_box)

        gel_box = QGroupBox("Gel Co-Migration Grouping", tab)
        gform = QFormLayout(gel_box)
        gform.setSpacing(8)

        self.comig_tol_sb = QDoubleSpinBox(gel_box)
        self.comig_tol_sb.setRange(0.0, 20.0)
        self.comig_tol_sb.setSingleStep(0.5)
        self.comig_tol_sb.setDecimals(1)
        self.comig_tol_sb.setValue(5.0)
        self.comig_tol_sb.setSuffix("%")
        self.comig_tol_sb.setToolTip(
            "Relative size tolerance within which distinct amplicons in a lane are flagged as co-migrating."
        )
        self.comig_tol_sb.valueChanged.connect(lambda _v: self._update_param_summary())
        gform.addRow("Co-migration tolerance:", self.comig_tol_sb)
        lay.addWidget(gel_box)

        reset_row = QHBoxLayout()
        reset_btn = QPushButton("Reset Defaults", tab)
        reset_btn.clicked.connect(self._reset_default_parameters)
        reset_row.addWidget(reset_btn)
        reset_row.addStretch(1)
        lay.addLayout(reset_row)
        lay.addStretch(1)
        return tab

    def _reset_default_parameters(self) -> None:
        self.min_3prime_sb.setValue(12)
        self.max_mm_sb.setValue(2)
        self.max_amp_sb.setValue(15000)
        self.comig_tol_sb.setValue(5.0)
        self._update_param_summary()

    def _update_param_summary(self) -> None:
        if hasattr(self, "param_summary_lbl"):
            self.param_summary_lbl.setText(
                f"Params: 3'≥{self.min_3prime_sb.value()} bp · "
                f"≤{self.max_mm_sb.value()} mm · "
                f"max {self.max_amp_sb.value():,} bp · "
                f"co-mig {self.comig_tol_sb.value():.1f}%"
            )

    def _make_template_io_row(self, parent: QWidget) -> QHBoxLayout:
        row = QHBoxLayout()
        row.setSpacing(4)
        btn_file = QPushButton("Load File...", parent)
        btn_file.clicked.connect(self._load_templates_from_file)
        btn_paste = QPushButton("Paste FASTA...", parent)
        btn_paste.clicked.connect(self._paste_templates_fasta)
        row.addWidget(btn_file)
        row.addWidget(btn_paste)
        row.addStretch(1)
        return row

    def _build_simple_page(self) -> QWidget:
        page = QWidget(self)
        lay = QVBoxLayout(page)
        lay.setContentsMargins(2, 2, 2, 2)

        tpl_box = QGroupBox("Template", page)
        tlay = QVBoxLayout(tpl_box)
        self.simple_tpl_cb = QComboBox(tpl_box)
        tlay.addWidget(self.simple_tpl_cb)
        io_row = self._make_template_io_row(tpl_box)
        self.simple_split_pairs_chk = QCheckBox("Separate lane per primer pair", tpl_box)
        self.simple_split_pairs_chk.setToolTip(
            "When checked, products of distinct (forward, reverse) primer pairs within a set "
            "are placed in separate gel lanes. Leave unchecked to show all bands from a "
            "multi-primer (3+) reaction together in its set lane."
        )
        self.simple_split_pairs_chk.setChecked(False)
        io_row.addWidget(self.simple_split_pairs_chk)
        tlay.addLayout(io_row)
        lay.addWidget(tpl_box)

        pbox = QGroupBox("Primer Sets (Each Set = Separate Lane; 2+ Primers per Set)", page)
        play = QVBoxLayout(pbox)
        self.simple_primer_sets = _QtPrimerSetManagerWidget(
            get_annotation_sources=self._simple_annotation_sources,
            get_open_window_records=self._all_open_records,
            default_prefix="Set",
            parent=pbox,
        )
        self.simple_primers = self.simple_primer_sets.editor
        play.addWidget(self.simple_primer_sets)
        lay.addWidget(pbox, stretch=1)
        return page

    def _build_nested_page(self) -> QWidget:
        page = QWidget(self)
        lay = QVBoxLayout(page)
        lay.setContentsMargins(2, 2, 2, 2)

        tpl_box = QGroupBox("Template", page)
        tlay = QVBoxLayout(tpl_box)
        self.nested_tpl_cb = QComboBox(tpl_box)
        tlay.addWidget(self.nested_tpl_cb)
        io_row = self._make_template_io_row(tpl_box)
        self.nested_show_r1_chk = QCheckBox("Show Round 1 (Outer) lane", tpl_box)
        self.nested_show_r1_chk.setChecked(True)
        io_row.addWidget(self.nested_show_r1_chk)
        tlay.addLayout(io_row)
        lay.addWidget(tpl_box)

        tabs = QTabWidget(page)
        self.nested_outer_primers = _QtPrimerTableWidget(
            get_annotation_sources=self._nested_annotation_sources,
            get_open_window_records=self._all_open_records,
            parent=tabs,
        )
        self.nested_inner_primers = _QtPrimerTableWidget(
            get_annotation_sources=self._nested_annotation_sources,
            get_open_window_records=self._all_open_records,
            parent=tabs,
        )
        tabs.addTab(self.nested_outer_primers, "Outer Primers (Round 1)")
        tabs.addTab(self.nested_inner_primers, "Inner Primers (Round 2)")
        lay.addWidget(tabs, stretch=1)
        return page

    def _build_genotyping_page(self) -> QWidget:
        """Three-list genotyping layout per Plan 001 Decision D3."""
        page = QWidget(self)
        lay = QVBoxLayout(page)
        lay.setContentsMargins(2, 2, 2, 2)

        self.geno_tabs = QTabWidget(page)

        # Tab 1: Sample Templates
        t1 = QWidget(self.geno_tabs)
        t1_lay = QVBoxLayout(t1)
        t1_lay.addWidget(QLabel("Check allele templates available for genotyping:", t1))
        self.geno_tpl_list = QListWidget(t1)
        t1_lay.addWidget(self.geno_tpl_list, stretch=1)
        t1_btns = self._make_template_io_row(t1)
        btn_sel_all = QPushButton("Check All", t1)
        btn_sel_all.clicked.connect(self._geno_check_all_templates)
        t1_btns.addWidget(btn_sel_all)
        t1_lay.addLayout(t1_btns)
        self.geno_tabs.addTab(t1, "1. Templates")

        # Tab 2: Samples
        t2 = QWidget(self.geno_tabs)
        t2_lay = QVBoxLayout(t2)
        preset_btn = QPushButton("Generate Standard Genotypes (WT / Het / Hom + NTC)", t2)
        preset_btn.clicked.connect(self._geno_generate_standard_samples)
        t2_lay.addWidget(preset_btn)

        self.geno_sample_table = QTableWidget(0, 2, t2)
        self.geno_sample_table.setHorizontalHeaderLabels(["Sample Lane", "Allele Templates"])
        self.geno_sample_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.geno_sample_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        shdr = self.geno_sample_table.horizontalHeader()
        shdr.setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        shdr.setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        self.geno_sample_table.doubleClicked.connect(self._geno_edit_sample)
        t2_lay.addWidget(self.geno_sample_table, stretch=1)

        s_btns = QHBoxLayout()
        b_add_s = QPushButton("+ Add Sample...", t2)
        b_add_s.clicked.connect(self._geno_add_sample)
        b_ed_s = QPushButton("Edit...", t2)
        b_ed_s.clicked.connect(self._geno_edit_sample)
        b_rm_s = QPushButton("Remove", t2)
        b_rm_s.clicked.connect(self._geno_remove_sample)
        s_btns.addWidget(b_add_s)
        s_btns.addWidget(b_ed_s)
        s_btns.addWidget(b_rm_s)
        s_btns.addStretch(1)
        t2_lay.addLayout(s_btns)
        self.geno_tabs.addTab(t2, "2. Samples")

        # Tab 3: Primer Sets (one gel group per Primer Set x Sample; 2+ primers per set)
        t3 = QWidget(self.geno_tabs)
        t3_lay = QVBoxLayout(t3)
        self.geno_primer_sets = _QtPrimerSetManagerWidget(
            get_annotation_sources=self._geno_checked_templates,
            get_open_window_records=self._all_open_records,
            default_prefix="Assay",
            parent=t3,
        )
        self.geno_pset_combo = self.geno_primer_sets.set_combo
        self.geno_pset_editor = self.geno_primer_sets.editor
        t3_lay.addWidget(self.geno_primer_sets, stretch=1)
        self.geno_tabs.addTab(t3, "3. Primer Sets")

        lay.addWidget(self.geno_tabs, stretch=1)
        return page

    def _build_overlap_page(self) -> QWidget:
        page = QWidget(self)
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)

        split = QSplitter(Qt.Orientation.Vertical, page)
        lay.addWidget(split, stretch=1)

        tpl_box = QGroupBox("Overlapping Fragments (Ordered 5' -> 3')", split)
        tlay = QVBoxLayout(tpl_box)
        self.overlap_list = QListWidget(tpl_box)
        tlay.addWidget(self.overlap_list, stretch=1)

        ov_btns = QHBoxLayout()
        b_add = QPushButton("+ Add...", tpl_box)
        b_add.clicked.connect(self._overlap_add_templates)
        b_up = QPushButton("Up", tpl_box)
        b_up.clicked.connect(lambda: self._overlap_move(-1))
        b_dn = QPushButton("Down", tpl_box)
        b_dn.clicked.connect(lambda: self._overlap_move(1))
        b_rm = QPushButton("Remove", tpl_box)
        b_rm.clicked.connect(self._overlap_remove)
        ov_btns.addWidget(b_add)
        ov_btns.addWidget(b_up)
        ov_btns.addWidget(b_dn)
        ov_btns.addWidget(b_rm)
        ov_btns.addStretch(1)
        tlay.addLayout(ov_btns)

        ov_opt = QHBoxLayout()
        ov_opt.addWidget(QLabel("Min overlap:", tpl_box))
        self.min_overlap_sb = QSpinBox(tpl_box)
        self.min_overlap_sb.setRange(8, 100)
        self.min_overlap_sb.setValue(15)
        self.min_overlap_sb.setSuffix(" bp")
        ov_opt.addWidget(self.min_overlap_sb)
        self.open_fused_btn = QPushButton("Open Fused...", tpl_box)
        self.open_fused_btn.setEnabled(False)
        self.open_fused_btn.clicked.connect(self.open_fused_intermediate)
        ov_opt.addWidget(self.open_fused_btn)
        ov_opt.addStretch(1)
        tlay.addLayout(ov_opt)
        tlay.addLayout(self._make_template_io_row(tpl_box))
        split.addWidget(tpl_box)

        pbox = QGroupBox("Flanking Primers", split)
        play = QVBoxLayout(pbox)
        self.overlap_primers = _QtPrimerTableWidget(
            get_annotation_sources=self._overlap_selected_templates,
            get_open_window_records=self._all_open_records,
            parent=pbox,
        )
        play.addWidget(self.overlap_primers)
        split.addWidget(pbox)
        split.setSizes([240, 260])
        return page

    def _build_spliced_page(self) -> QWidget:
        page = QWidget(self)
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)

        split = QSplitter(Qt.Orientation.Vertical, page)
        lay.addWidget(split, stretch=1)

        g_box = QGroupBox("Genomic DNA (Spliced per CDS / mRNA) & cDNA", split)
        glay = QVBoxLayout(g_box)
        glay.setSpacing(4)

        grow = QHBoxLayout()
        grow.addWidget(QLabel("gDNA:", g_box))
        self.spliced_gdna_cb = QComboBox(g_box)
        self.spliced_gdna_cb.currentIndexChanged.connect(self._update_spliced_isoform_summary)
        grow.addWidget(self.spliced_gdna_cb, stretch=1)
        glay.addLayout(grow)

        iso_row = QHBoxLayout()
        self.spliced_iso_lbl = QLabel("No genomic DNA selected.", g_box)
        self.spliced_iso_lbl.setWordWrap(True)
        iso_row.addWidget(self.spliced_iso_lbl, stretch=1)
        self.open_spliced_isoforms_btn = QPushButton("Open Spliced...", g_box)
        self.open_spliced_isoforms_btn.setToolTip(
            "Open the intron-spliced isoform sequences extracted from CDS/mRNA annotations in PyBioEdit"
        )
        self.open_spliced_isoforms_btn.setEnabled(False)
        self.open_spliced_isoforms_btn.clicked.connect(self.open_spliced_isoforms)
        iso_row.addWidget(self.open_spliced_isoforms_btn)
        glay.addLayout(iso_row)

        opt_row = QHBoxLayout()
        self.spliced_include_gdna_chk = QCheckBox("Include gDNA lane", g_box)
        self.spliced_include_gdna_chk.setChecked(True)
        opt_row.addWidget(self.spliced_include_gdna_chk)
        self.spliced_sep_isoforms_chk = QCheckBox("Separate lane per isoform", g_box)
        self.spliced_sep_isoforms_chk.setChecked(False)
        opt_row.addWidget(self.spliced_sep_isoforms_chk)
        opt_row.addStretch(1)
        glay.addLayout(opt_row)

        glay.addWidget(QLabel("Additional / Direct cDNA (optional):", g_box))
        self.spliced_cdna_list = QListWidget(g_box)
        glay.addWidget(self.spliced_cdna_list, stretch=1)
        glay.addLayout(self._make_template_io_row(g_box))
        split.addWidget(g_box)

        pbox = QGroupBox("Exon-Spanning Primer Sets (2+ Primers/Set)", split)
        play = QVBoxLayout(pbox)
        self.spliced_primer_sets = _QtPrimerSetManagerWidget(
            get_annotation_sources=self._spliced_annotation_sources,
            get_open_window_records=self._all_open_records,
            default_prefix="Set",
            parent=pbox,
        )
        self.spliced_primers = self.spliced_primer_sets.editor
        play.addWidget(self.spliced_primer_sets)
        split.addWidget(pbox)
        split.setSizes([250, 260])
        return page

    # ------------------------------------------------------------------
    # Pool & Widget Population Helpers
    # ------------------------------------------------------------------
    def _all_open_records(self) -> list[SequenceRecord]:
        seen: set[tuple[str, str]] = set()
        merged: list[SequenceRecord] = []
        for rec in list(self._open_window_records) + list(self.template_pool):
            sig = (rec.name, rec.ungapped_sequence_str)
            if sig not in seen:
                seen.add(sig)
                merged.append(rec)
        return merged

    def _populate_ladder_combo(self, keep_name: str | None = None) -> None:
        cur = keep_name or self.ladder_cb.currentText()
        self._ladders = get_all_ladders()
        self.ladder_cb.blockSignals(True)
        self.ladder_cb.clear()
        for name in self._ladders:
            self.ladder_cb.addItem(name)
        if cur in self._ladders:
            self.ladder_cb.setCurrentText(cur)
        self.ladder_cb.blockSignals(False)

    def _populate_template_widgets(self) -> None:
        prev_simple = self.simple_tpl_cb.currentIndex()
        prev_nested = self.nested_tpl_cb.currentIndex()
        prev_gdna = self.spliced_gdna_cb.currentData()

        for cb in (self.simple_tpl_cb, self.nested_tpl_cb):
            cb.blockSignals(True)
            cb.clear()
            for idx, rec in enumerate(self.template_pool):
                cb.addItem(f"{rec.name} ({rec.ungapped_length} bp, {rec.topology})", idx)
            cb.blockSignals(False)

        if self.template_pool:
            s_idx = prev_simple if 0 <= prev_simple < len(self.template_pool) else self._initial_idx
            n_idx = prev_nested if 0 <= prev_nested < len(self.template_pool) else self._initial_idx
            self.simple_tpl_cb.setCurrentIndex(s_idx)
            self.nested_tpl_cb.setCurrentIndex(n_idx)

        self.spliced_gdna_cb.blockSignals(True)
        self.spliced_gdna_cb.clear()
        self.spliced_gdna_cb.addItem("(None — cDNA collection only)", -1)
        for idx, rec in enumerate(self.template_pool):
            self.spliced_gdna_cb.addItem(f"{rec.name} ({rec.ungapped_length} bp)", idx)
        if isinstance(prev_gdna, int) and -1 <= prev_gdna < len(self.template_pool):
            pos = self.spliced_gdna_cb.findData(prev_gdna)
            if pos >= 0:
                self.spliced_gdna_cb.setCurrentIndex(pos)
        elif self.template_pool:
            pos = self.spliced_gdna_cb.findData(self._initial_idx)
            if pos >= 0:
                self.spliced_gdna_cb.setCurrentIndex(pos)
        self.spliced_gdna_cb.blockSignals(False)
        self._update_spliced_isoform_summary()

        previously_checked = {
            self.geno_tpl_list.item(i).data(Qt.ItemDataRole.UserRole)
            for i in range(self.geno_tpl_list.count())
            if self.geno_tpl_list.item(i).checkState() == Qt.CheckState.Checked
        }
        self.geno_tpl_list.clear()
        for idx, rec in enumerate(self.template_pool):
            it = QListWidgetItem(f"{rec.name} ({rec.ungapped_length} bp, {rec.topology})")
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            checked = (idx in previously_checked) if previously_checked else True
            it.setCheckState(Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked)
            it.setData(Qt.ItemDataRole.UserRole, idx)
            self.geno_tpl_list.addItem(it)

        prev_cdna = {
            self.spliced_cdna_list.item(i).data(Qt.ItemDataRole.UserRole)
            for i in range(self.spliced_cdna_list.count())
            if self.spliced_cdna_list.item(i).checkState() == Qt.CheckState.Checked
        }
        self.spliced_cdna_list.clear()
        for idx, rec in enumerate(self.template_pool):
            it = QListWidgetItem(f"{rec.name} ({rec.ungapped_length} bp)")
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(Qt.CheckState.Checked if idx in prev_cdna else Qt.CheckState.Unchecked)
            it.setData(Qt.ItemDataRole.UserRole, idx)
            self.spliced_cdna_list.addItem(it)

        if self.overlap_list.count() == 0 and len(self.template_pool) >= 2:
            for idx in range(min(2, len(self.template_pool))):
                rec = self.template_pool[idx]
                it = QListWidgetItem(f"{rec.name} ({rec.ungapped_length} bp)")
                it.setData(Qt.ItemDataRole.UserRole, idx)
                self.overlap_list.addItem(it)

    def _add_records_to_pool(self, new_records: Sequence[SequenceRecord]) -> None:
        if not new_records:
            return
        existing_names = {r.name for r in self.template_pool}
        for rec in new_records:
            cloned = rec.clone()
            base_name = cloned.name
            suffix = 2
            while cloned.name in existing_names:
                cloned.name = f"{base_name}_{suffix}"
                suffix += 1
            existing_names.add(cloned.name)
            self.template_pool.append(cloned)
        self._populate_template_widgets()

    def _load_templates_from_file(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Load Template Sequence File",
            "",
            "Sequence Files (*.fa *.fasta *.fna *.gb *.gbk *.genbank *.dna *.embl *.fastq);;All Files (*)",
        )
        if not path:
            return
        try:
            recs = read_sequence_file(path)
        except Exception as exc:
            QMessageBox.critical(self, "Load Error", f"Could not load {path}:\n{exc}")
            return
        if not recs:
            QMessageBox.information(self, "No Sequences", "No sequences were found in that file.")
            return
        self._add_records_to_pool(recs)
        self.statusBar().showMessage(f"Loaded {len(recs)} template(s) from {Path(path).name}", 4000)

    def _paste_templates_fasta(self) -> None:
        dlg = _QtPasteFastaDialog(parent=self)
        if dlg.exec() == QDialog.DialogCode.Accepted and dlg.records:
            self._add_records_to_pool(dlg.records)
            self.statusBar().showMessage(f"Added {len(dlg.records)} pasted template(s).", 4000)

    # ------------------------------------------------------------------
    # Mode-Specific Helpers
    # ------------------------------------------------------------------
    def set_workflow_mode(self, mode_key: str) -> None:
        idx = self.mode_cb.findData(mode_key)
        if idx >= 0:
            self.mode_cb.setCurrentIndex(idx)

    def current_workflow_mode(self) -> str:
        return str(self.mode_cb.currentData() or "simple")

    def _on_mode_changed(self, idx: int) -> None:
        if 0 <= idx < self.mode_stack.count():
            self.mode_stack.setCurrentIndex(idx)
        self.run_simulation()

    def _simple_annotation_sources(self) -> list[SequenceRecord]:
        idx = self.simple_tpl_cb.currentData()
        if isinstance(idx, int) and 0 <= idx < len(self.template_pool):
            return [self.template_pool[idx]]
        return []

    def _nested_annotation_sources(self) -> list[SequenceRecord]:
        idx = self.nested_tpl_cb.currentData()
        if isinstance(idx, int) and 0 <= idx < len(self.template_pool):
            return [self.template_pool[idx]]
        return []

    def _geno_checked_templates(self) -> list[SequenceRecord]:
        out: list[SequenceRecord] = []
        for i in range(self.geno_tpl_list.count()):
            it = self.geno_tpl_list.item(i)
            if it.checkState() == Qt.CheckState.Checked:
                idx = int(it.data(Qt.ItemDataRole.UserRole))
                if 0 <= idx < len(self.template_pool):
                    out.append(self.template_pool[idx])
        return out

    def _geno_check_all_templates(self) -> None:
        for i in range(self.geno_tpl_list.count()):
            self.geno_tpl_list.item(i).setCheckState(Qt.CheckState.Checked)

    def _geno_generate_standard_samples(self) -> None:
        tpls = self._geno_checked_templates()
        if not tpls:
            QMessageBox.information(
                self,
                "No Allele Templates",
                "Check at least one template in '1. Templates' first.",
            )
            return
        self._geno_samples = build_standard_genotyping_samples([r.name for r in tpls], include_ntc=True)
        self._refresh_geno_samples_table()

    def _refresh_geno_samples_table(self) -> None:
        self.geno_sample_table.setRowCount(len(self._geno_samples))
        for r, sample in enumerate(self._geno_samples):
            self.geno_sample_table.setItem(r, 0, QTableWidgetItem(sample.name))
            desc = ", ".join(sample.template_names) if sample.template_names else "(None — NTC / H2O)"
            self.geno_sample_table.setItem(r, 1, QTableWidgetItem(desc))

    def _geno_add_sample(self) -> None:
        names = [r.name for r in self._geno_checked_templates()]
        dlg = _QtEditSampleDialog(names, parent=self)
        if dlg.exec() == QDialog.DialogCode.Accepted and dlg.sample is not None:
            self._geno_samples.append(dlg.sample)
            self._refresh_geno_samples_table()

    def _geno_edit_sample(self) -> None:
        row = self.geno_sample_table.currentRow()
        if not (0 <= row < len(self._geno_samples)):
            return
        names = [r.name for r in self._geno_checked_templates()]
        dlg = _QtEditSampleDialog(names, initial_sample=self._geno_samples[row], parent=self)
        if dlg.exec() == QDialog.DialogCode.Accepted and dlg.sample is not None:
            self._geno_samples[row] = dlg.sample
            self._refresh_geno_samples_table()

    def _geno_remove_sample(self) -> None:
        rows = sorted({idx.row() for idx in self.geno_sample_table.selectedIndexes()}, reverse=True)
        for r in rows:
            if 0 <= r < len(self._geno_samples):
                self._geno_samples.pop(r)
        self._refresh_geno_samples_table()

    @property
    def _geno_primer_sets(self) -> list[tuple[str, list[Primer]]]:
        return self.geno_primer_sets.sets

    @_geno_primer_sets.setter
    def _geno_primer_sets(self, value: list[tuple[str, list[Primer]]]) -> None:
        self.geno_primer_sets.sets = list(value)

    def _refresh_geno_pset_list(self) -> None:
        self.geno_primer_sets.refresh_list()

    def _overlap_selected_templates(self) -> list[SequenceRecord]:
        out: list[SequenceRecord] = []
        for i in range(self.overlap_list.count()):
            idx = int(self.overlap_list.item(i).data(Qt.ItemDataRole.UserRole))
            if 0 <= idx < len(self.template_pool):
                out.append(self.template_pool[idx])
        return out

    def _overlap_add_templates(self) -> None:
        if not self.template_pool:
            QMessageBox.information(self, "No Templates", "Load or paste template sequences first.")
            return
        dlg = _QtSelectRecordsDialog(
            self.template_pool,
            title="Add Fragments for Overlap PCR",
            prompt="Check fragments to append to the overlap order:",
            parent=self,
        )
        if dlg.exec() == QDialog.DialogCode.Accepted:
            for rec in dlg.selected_records:
                if rec in self.template_pool:
                    idx = self.template_pool.index(rec)
                    it = QListWidgetItem(f"{rec.name} ({rec.ungapped_length} bp)")
                    it.setData(Qt.ItemDataRole.UserRole, idx)
                    self.overlap_list.addItem(it)

    def _overlap_move(self, delta: int) -> None:
        row = self.overlap_list.currentRow()
        target = row + delta
        if not (0 <= row < self.overlap_list.count() and 0 <= target < self.overlap_list.count()):
            return
        item = self.overlap_list.takeItem(row)
        self.overlap_list.insertItem(target, item)
        self.overlap_list.setCurrentRow(target)

    def _overlap_remove(self) -> None:
        row = self.overlap_list.currentRow()
        if 0 <= row < self.overlap_list.count():
            self.overlap_list.takeItem(row)

    def _spliced_genomic_record(self) -> SequenceRecord | None:
        idx = self.spliced_gdna_cb.currentData()
        if isinstance(idx, int) and 0 <= idx < len(self.template_pool):
            return self.template_pool[idx]
        return None

    def _spliced_cdna_records(self) -> list[SequenceRecord]:
        out: list[SequenceRecord] = []
        for i in range(self.spliced_cdna_list.count()):
            it = self.spliced_cdna_list.item(i)
            if it.checkState() == Qt.CheckState.Checked:
                idx = int(it.data(Qt.ItemDataRole.UserRole))
                if 0 <= idx < len(self.template_pool):
                    out.append(self.template_pool[idx])
        return out

    def _spliced_annotation_sources(self) -> list[SequenceRecord]:
        srcs: list[SequenceRecord] = []
        g = self._spliced_genomic_record()
        if g is not None:
            srcs.append(g)
        srcs.extend(self._spliced_cdna_records())
        return srcs

    def _update_spliced_isoform_summary(self) -> None:
        g = self._spliced_genomic_record()
        if g is None:
            self.spliced_iso_lbl.setText("Genomic DNA skipped; using checked cDNA collection only.")
            self.open_spliced_isoforms_btn.setEnabled(False)
            return
        isos = extract_spliced_isoforms(g)
        self.open_spliced_isoforms_btn.setEnabled(bool(isos))
        if isos:
            names = ", ".join(f"{r.name} ({r.ungapped_length} bp)" for r in isos[:3])
            extra = f" (+{len(isos) - 3} more)" if len(isos) > 3 else ""
            self.spliced_iso_lbl.setText(f"Spliced {len(isos)} CDS/mRNA isoform(s): {names}{extra}")
        else:
            self.spliced_iso_lbl.setText("No CDS, mRNA, transcript, or multi-exon features detected on gDNA.")

    # ------------------------------------------------------------------
    # Simulation Execution & Results Display
    # ------------------------------------------------------------------
    def _pcr_opts(self) -> dict:
        return {
            "min_3prime_match": int(self.min_3prime_sb.value()),
            "max_mismatches": int(self.max_mm_sb.value()),
            "max_amplicon_bp": int(self.max_amp_sb.value()),
        }

    def _build_gel_config(self) -> GelSimulationConfig:
        return GelSimulationConfig(
            concentration_pct=float(self.conc_sb.value()),
            matrix_type="agarose_dna",
            detection_method="stain",
            dark_uv_style=bool(self.dark_gel_chk.isChecked()),
            show_band_labels=bool(self.labels_chk.isChecked()),
            ladder_name=self.ladder_cb.currentText() or "NEB 1 kb Plus",
        )

    def _refresh_gel_style(self) -> None:
        self.gel_config = self._build_gel_config()
        self.gel_canvas.set_data(self._last_lanes, config=self.gel_config)

    def run_simulation(self) -> list[GelLane]:
        """Run the active Virtual PCR workflow and update the gel canvas and amplicons table."""
        mode = self.current_workflow_mode()
        opts = self._pcr_opts()
        lane_specs: list[tuple[str, str, list[PcrAmplicon]]] = []
        self._last_overlap_fused = []
        self.open_fused_btn.setEnabled(False)
        status_note = ""

        if mode == "simple":
            srcs = self._simple_annotation_sources()
            psets = self.simple_primer_sets.primer_sets()
            if srcs and psets:
                tpl = srcs[0]
                lane_specs = simulate_simple_pcr(
                    tpl,
                    psets,
                    split_pairs=bool(self.simple_split_pairs_chk.isChecked()),
                    **opts,
                )
            else:
                status_note = "Select a template and add >=2 primers to at least one primer set."

        elif mode == "nested":
            srcs = self._nested_annotation_sources()
            outer_p = self.nested_outer_primers.primers()
            inner_p = self.nested_inner_primers.primers()
            if srcs and outer_p and inner_p:
                tpl = srcs[0]
                r1, r2 = simulate_nested_pcr(
                    tpl,
                    PrimerSet("Outer (R1)", tuple(outer_p)),
                    PrimerSet("Inner (R2)", tuple(inner_p)),
                    **opts,
                )
                if self.nested_show_r1_chk.isChecked():
                    lane_specs.append(("Round 1 (Outer)", tpl.name, r1))
                lane_specs.append(("Round 2 (Inner)", tpl.name, r2))
            else:
                status_note = "Provide a template, outer primers, and inner primers for Nested PCR."

        elif mode == "genotyping":
            tpl_list = self._geno_checked_templates()
            tpl_map = {r.name: r for r in tpl_list}
            psets = self.geno_primer_sets.primer_sets()
            if tpl_map and self._geno_samples and psets:
                lane_specs = simulate_genotyping_pcr(tpl_map, self._geno_samples, psets, **opts)
            else:
                status_note = "Check templates, define samples (or click Standard Preset), and add primers."

        elif mode == "overlap":
            frags = self._overlap_selected_templates()
            primers = self.overlap_primers.primers()
            if len(frags) >= 2 and primers:
                fused, amps = simulate_overlap_pcr(
                    frags,
                    PrimerSet("Overlap", tuple(primers)),
                    min_overlap=int(self.min_overlap_sb.value()),
                    **opts,
                )
                self._last_overlap_fused = fused
                self.open_fused_btn.setEnabled(bool(fused))
                if fused:
                    lane_specs.append(("SOE Product", fused[0].name, amps))
                    status_note = f"Fused intermediate: {len(fused[0])} bp"
                else:
                    lane_specs.append(("SOE Product", "No overlap", []))
                    status_note = f"No >= {self.min_overlap_sb.value()} bp terminal overlap found between fragments."
            else:
                status_note = "Add >=2 overlapping fragments and flanking primers for SOE PCR."

        elif mode == "spliced":
            g_rec = self._spliced_genomic_record()
            cdna = self._spliced_cdna_records()
            psets = self.spliced_primer_sets.primer_sets()
            if (g_rec is not None or cdna) and psets:
                multi_psets = len(psets) > 1
                sep_iso = bool(self.spliced_sep_isoforms_chk.isChecked())
                inc_gdna = bool(self.spliced_include_gdna_chk.isChecked())
                for pset in psets:
                    res = simulate_spliced_pcr(
                        pset,
                        genomic_record=g_rec,
                        cdna_records=cdna,
                        separate_isoform_lanes=sep_iso,
                        include_gdna=inc_gdna,
                        **opts,
                    )
                    grp = pset.name if multi_psets else ""
                    for lane_name, amps in res.items():
                        lane_specs.append((lane_name, grp, amps))
            else:
                status_note = "Select genomic DNA and/or cDNA records and add primers."

        self.gel_config = self._build_gel_config()
        comig_tol = float(self.comig_tol_sb.value()) / 100.0
        lanes = amplicons_to_gel_lanes(
            lane_specs,
            ladder_name=self.gel_config.ladder_name,
            comigration_rel_tol=comig_tol,
            include_ladder=True,
        )
        self._last_lanes = lanes
        self.gel_canvas.set_data(lanes, config=self.gel_config)
        self._populate_amplicon_table(lanes, status_note)
        return lanes

    def _populate_amplicon_table(self, lanes: Sequence[GelLane], status_note: str) -> None:
        self._table_amplicons = []
        self.amplicon_table.setRowCount(0)

        comig_bands = 0
        suppressed_count = 0
        for lane in lanes:
            if lane.is_ladder:
                continue
            for band in lane.bands:
                is_comig = bool(band.meta.get("comigrating"))
                if is_comig:
                    comig_bands += 1
                amps: list[PcrAmplicon] = list(band.meta.get("amplicons") or [])
                for amp in amps:
                    r = self.amplicon_table.rowCount()
                    self.amplicon_table.insertRow(r)
                    self._table_amplicons.append((lane.name, lane.group_label, amp))

                    coords = f"{amp.fwd_site.bind_start}..{amp.rev_site.bind_end}"
                    if amp.fwd_site.wraps_origin or amp.rev_site.wraps_origin:
                        coords += " (wrap)"
                    notes = list(amp.warnings)
                    if is_comig:
                        notes.append(f"Co-migrates ({len(amps)}x band: {band.label})")
                    if amp.fwd_site.tail_5prime or amp.rev_site.tail_5prime:
                        notes.append(
                            f"5' tails: +{len(amp.fwd_site.tail_5prime)}/+{len(amp.rev_site.tail_5prime)} bp"
                        )

                    vals = [
                        lane.name,
                        lane.group_label,
                        amp.name,
                        str(amp.length),
                        f"{amp.fwd_site.primer_name} + {amp.rev_site.primer_name}",
                        coords,
                        "; ".join(notes),
                    ]
                    for c, txt in enumerate(vals):
                        self.amplicon_table.setItem(r, c, QTableWidgetItem(txt))

            suppressed_amps: list[PcrAmplicon] = list(lane.meta.get("suppressed_amplicons") or [])
            for amp in suppressed_amps:
                suppressed_count += 1
                r = self.amplicon_table.rowCount()
                self.amplicon_table.insertRow(r)
                self._table_amplicons.append((lane.name, lane.group_label, amp))

                coords = f"{amp.fwd_site.bind_start}..{amp.rev_site.bind_end}"
                if amp.fwd_site.wraps_origin or amp.rev_site.wraps_origin:
                    coords += " (wrap)"
                notes = list(amp.warnings)
                if not any("nested" in n.lower() for n in notes):
                    notes.insert(0, f"Larger nested product (outcompeted by {amp.suppressed_by}; hidden on gel)")
                if amp.fwd_site.tail_5prime or amp.rev_site.tail_5prime:
                    notes.append(
                        f"5' tails: +{len(amp.fwd_site.tail_5prime)}/+{len(amp.rev_site.tail_5prime)} bp"
                    )

                vals = [
                    lane.name,
                    lane.group_label,
                    f"[Nested] {amp.name}",
                    str(amp.length),
                    f"{amp.fwd_site.primer_name} + {amp.rev_site.primer_name}",
                    coords,
                    "; ".join(notes),
                ]
                muted_fg = QBrush(QColor("#78909c"))
                for c, txt in enumerate(vals):
                    item = QTableWidgetItem(txt)
                    f = item.font()
                    f.setItalic(True)
                    item.setFont(f)
                    item.setForeground(muted_fg)
                    self.amplicon_table.setItem(r, c, item)

        n_sample_lanes = sum(1 for l in lanes if not l.is_ladder)
        n_amps = len(self._table_amplicons)
        parts = [f"{n_sample_lanes} lane(s)", f"{n_amps} amplicon(s)"]
        if suppressed_count:
            parts.append(f"{suppressed_count} larger nested hidden on gel")
        if comig_bands:
            parts.append(f"{comig_bands} co-migrating band(s)")
        if status_note:
            parts.append(status_note)
        summary = " | ".join(parts)
        self.summary_lbl.setText(summary)
        self.statusBar().showMessage(summary)

    def _on_gel_band_selected(self, lane_idx: int, band_idx: int) -> None:
        if not (0 <= lane_idx < len(self._last_lanes)):
            return
        lane = self._last_lanes[lane_idx]
        if lane.is_ladder or not (0 <= band_idx < len(lane.bands)):
            return
        band = lane.bands[band_idx]
        target_amps = set(id(a) for a in (band.meta.get("amplicons") or []))
        if not target_amps:
            return
        self.amplicon_table.clearSelection()
        first_row = None
        for r, (_ln, _grp, amp) in enumerate(self._table_amplicons):
            if id(amp) in target_amps:
                self.amplicon_table.selectRow(r)
                if first_row is None:
                    first_row = r
        if first_row is not None:
            self.amplicon_table.scrollToItem(self.amplicon_table.item(first_row, 0))

    # ------------------------------------------------------------------
    # Actions & Exports
    # ------------------------------------------------------------------
    def _selected_amplicon_records(self) -> list[SequenceRecord]:
        rows = sorted({idx.row() for idx in self.amplicon_table.selectedIndexes()})
        if not rows and len(self._table_amplicons) == 1:
            rows = [0]
        recs: list[SequenceRecord] = []
        for r in rows:
            if 0 <= r < len(self._table_amplicons):
                recs.append(self._table_amplicons[r][2].to_sequence_record())
        return recs

    def open_selected_amplicons(self) -> None:
        recs = self._selected_amplicon_records()
        if not recs:
            QMessageBox.information(self, "No Selection", "Select one or more amplicon rows first.")
            return
        title = recs[0].name if len(recs) == 1 else f"PCR Amplicons ({len(recs)})"
        if self._on_open_records is not None:
            self._on_open_records(recs, title)
            self.statusBar().showMessage(f"Opened {len(recs)} amplicon(s) in PyBioEdit.", 4000)
        else:
            QMessageBox.information(
                self,
                "Amplicon Ready",
                f"Prepared {len(recs)} amplicon record(s): {', '.join(r.name for r in recs)}",
            )

    def open_fused_intermediate(self) -> None:
        if not self._last_overlap_fused:
            return
        recs = [r.clone() for r in self._last_overlap_fused]
        if self._on_open_records is not None:
            self._on_open_records(recs, recs[0].name)
            self.statusBar().showMessage(f"Opened fused intermediate '{recs[0].name}' in PyBioEdit.", 4000)

    def open_spliced_isoforms(self) -> None:
        g_rec = self._spliced_genomic_record()
        if g_rec is None:
            return
        isos = extract_spliced_isoforms(g_rec)
        if not isos:
            QMessageBox.information(
                self,
                "No Spliced Isoforms",
                "No CDS, mRNA, transcript, or multi-exon features were found on the selected genomic template.",
            )
            return
        title = f"{g_rec.name} — Spliced Isoforms ({len(isos)})"
        if self._on_open_records is not None:
            self._on_open_records(isos, title)
            self.statusBar().showMessage(f"Opened {len(isos)} spliced isoform(s) in PyBioEdit.", 4000)

    def copy_selected_fasta(self) -> None:
        recs = self._selected_amplicon_records()
        if not recs:
            QMessageBox.information(self, "No Selection", "Select one or more amplicon rows first.")
            return
        fasta = "\n".join(f">{r.name}\n{r.ungapped_sequence_str}" for r in recs)
        cb = QGuiApplication.clipboard()
        if cb is not None:
            cb.setText(fasta)
        self.statusBar().showMessage(f"Copied {len(recs)} amplicon FASTA sequence(s) to clipboard.", 4000)

    def open_ladder_manager(self) -> None:
        dlg = QtCustomLadderDialog(parent=self)
        dlg.exec()
        self._populate_ladder_combo()
        self.run_simulation()

    def export_gel_svg(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Virtual PCR Gel SVG", "virtual_pcr_gel.svg", "SVG (*.svg)"
        )
        if not path:
            return
        try:
            mode_label = self.mode_cb.currentText()
            svg = render_gel_svg(
                self.gel_canvas.lanes,
                config=self.gel_config,
                title=f"Virtual PCR — {mode_label}",
            )
            Path(path).write_text(svg, encoding="utf-8")
            self.statusBar().showMessage(f"Exported gel SVG to {path}", 5000)
        except Exception as exc:
            QMessageBox.critical(self, "SVG Export Error", str(exc))

    def export_gel_png(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Virtual PCR Gel PNG", "virtual_pcr_gel.png", "PNG (*.png)"
        )
        if not path:
            return
        try:
            pixmap = self.gel_canvas.grab()
            if not pixmap.save(path, "PNG"):
                raise OSError(f"Failed to write PNG file: {path}")
            self.statusBar().showMessage(f"Exported gel PNG to {path}", 5000)
        except Exception as exc:
            QMessageBox.critical(self, "PNG Export Error", str(exc))

    def export_table_csv(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export PCR Amplicons CSV", "virtual_pcr_amplicons.csv", "CSV (*.csv)"
        )
        if not path:
            return
        try:
            with open(path, "w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh)
                headers = [
                    self.amplicon_table.horizontalHeaderItem(c).text()
                    for c in range(self.amplicon_table.columnCount())
                ]
                writer.writerow(headers)
                for r in range(self.amplicon_table.rowCount()):
                    writer.writerow([
                        self.amplicon_table.item(r, c).text() if self.amplicon_table.item(r, c) else ""
                        for c in range(self.amplicon_table.columnCount())
                    ])
            self.statusBar().showMessage(f"Exported amplicons CSV to {path}", 5000)
        except Exception as exc:
            QMessageBox.critical(self, "CSV Export Error", str(exc))

    def refresh_icons(self, preferences: UserPreferences | None = None) -> None:
        if preferences is not None:
            self.preferences = preferences
        for key, act in self._icon_actions:
            act.setIcon(get_qicon(key, theme_name=self.preferences.ui_theme))
