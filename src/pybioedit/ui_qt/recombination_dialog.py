"""PySide6 Site-Specific Recombination Window (Plan 003 Milestone M3).

Supports Cre (lox), Flp (FRT), Dre (rox), and VCre (Vlox) intramolecular
recombination with site detection, annotation auditing & one-click repair,
visual orientation schematic, single/sequence/combination/pairwise modes,
and direct handoff of recombined alleles into Virtual PCR Genotyping.
"""

from __future__ import annotations

from typing import Callable, Sequence

from PySide6.QtCore import QPointF, QRectF, QSize, Qt
from PySide6.QtGui import QAction, QBrush, QColor, QFont, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QSplitter,
    QStackedWidget,
    QTableWidget,
    QTableWidgetItem,
    QToolBar,
    QVBoxLayout,
    QWidget,
)

from ..config.preferences import UserPreferences, load_preferences
from ..models import (
    LOX72_REVERSAL_NOTE,
    RECOMBINASE_ORDER,
    DetectedSite,
    RecombinationProduct,
    SequenceAnnotation,
    SequenceRecord,
    SiteAuditIssue,
    are_sites_compatible,
    audit_recombination_annotations,
    build_corrected_site_annotations,
    recombine_site_pair,
    simulate_recombination,
    simulate_recombination_combinations,
    simulate_recombination_sequence,
)
from .icons import get_qicon, is_dark_ui_theme

RECOMBINATION_MODES: tuple[tuple[str, str], ...] = (
    ("single", "Single Recombinase"),
    ("sequence", "Ordered Sequence (e.g. Flp -> Cre)"),
    ("combinations", "Compare Combinations (Mixed Sites)"),
    ("pairwise", "Explicit Site Pair"),
)

_RECOMB_COLORS: dict[str, str] = {
    "Cre": "#ef6c00",
    "Flp": "#00838f",
    "Dre": "#6a1b9a",
    "VCre": "#1565c0",
}


class _QtSiteSchematicWidget(QWidget):
    """Compact linear schematic showing detected recombination sites and orientations."""

    def __init__(self, preferences: UserPreferences | None = None, parent=None):
        super().__init__(parent)
        self.preferences = preferences or load_preferences()
        self._seq_len: int = 0
        self._topology: str = "linear"
        self._sites: list[DetectedSite] = []
        self.setMinimumHeight(68)
        self.setMaximumHeight(82)

    def set_data(self, seq_len: int, topology: str, sites: Sequence[DetectedSite]) -> None:
        self._seq_len = max(0, int(seq_len))
        self._topology = topology or "linear"
        self._sites = list(sites)
        self.update()

    def paintEvent(self, _event) -> None:
        painter = QPainter(self)
        try:
            painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
            w, h = self.width(), self.height()
            is_dark = is_dark_ui_theme(self.preferences.ui_theme)
            bg = QColor("#1f2428" if is_dark else "#f7f9fb")
            fg = QColor("#d0d7de" if is_dark else "#37474f")
            line_col = QColor("#6e7681" if is_dark else "#78909c")

            painter.fillRect(0, 0, w, h, bg)
            painter.setPen(QPen(QColor("#30363d" if is_dark else "#cfd8dc"), 1))
            painter.drawRect(0, 0, w - 1, h - 1)

            pad_x = 18.0
            mid_y = h * 0.56
            usable_w = max(20.0, w - 2.0 * pad_x)

            # Backbone line
            pen_style = Qt.PenStyle.DashLine if self._topology == "circular" else Qt.PenStyle.SolidLine
            painter.setPen(QPen(line_col, 2.5, pen_style))
            painter.drawLine(QPointF(pad_x, mid_y), QPointF(pad_x + usable_w, mid_y))

            lbl_font = QFont()
            lbl_font.setPointSize(7)
            painter.setFont(lbl_font)
            painter.setPen(fg)
            topo_tag = f"{self._seq_len:,} bp ({self._topology})" if self._seq_len else "No sequence"
            painter.drawText(QRectF(6, 2, w - 12, 15), Qt.AlignmentFlag.AlignLeft, topo_tag)

            if self._seq_len <= 0 or not self._sites:
                if self._seq_len > 0:
                    painter.drawText(
                        QRectF(pad_x, mid_y + 6, usable_w, 16),
                        Qt.AlignmentFlag.AlignCenter,
                        "No Cre / Flp / Dre / VCre sites detected",
                    )
                return

            # Draw directional triangles for each detected site
            for idx, site in enumerate(self._sites):
                frac = max(0.0, min(1.0, (site.start - 1) / max(1, self._seq_len)))
                cx = pad_x + frac * usable_w
                col = QColor(_RECOMB_COLORS.get(site.recombinase, "#ef6c00"))
                if site.is_low_activity:
                    col = col.darker(140)
                tri_w = 10.0
                tri_h = 12.0
                if site.strand == "+":
                    poly = QPolygonF(
                        [
                            QPointF(cx - tri_w * 0.5, mid_y - tri_h * 0.5),
                            QPointF(cx + tri_w * 0.5, mid_y),
                            QPointF(cx - tri_w * 0.5, mid_y + tri_h * 0.5),
                        ]
                    )
                else:
                    poly = QPolygonF(
                        [
                            QPointF(cx + tri_w * 0.5, mid_y - tri_h * 0.5),
                            QPointF(cx - tri_w * 0.5, mid_y),
                            QPointF(cx + tri_w * 0.5, mid_y + tri_h * 0.5),
                        ]
                    )
                painter.setPen(QPen(col.darker(130), 1.2))
                painter.setBrush(QBrush(col))
                painter.drawPolygon(poly)

                # Alternate label above/below to minimize crowding
                label_y = (mid_y - 23.0) if (idx % 2 == 0) else (mid_y + 9.0)
                painter.setPen(fg)
                painter.drawText(
                    QRectF(cx - 32.0, label_y, 64.0, 14.0),
                    Qt.AlignmentFlag.AlignCenter,
                    site.motif_name,
                )
        finally:
            painter.end()


class QtRecombinationWindow(QMainWindow):
    """Non-modal Site-Specific Recombination simulator (Cre / Flp / Dre / VCre)."""

    def __init__(
        self,
        records: Sequence[SequenceRecord] = (),
        initial_record_idx: int = 0,
        on_open_records: Callable[[list[SequenceRecord], str | None], None] | None = None,
        on_append_records: Callable[[list[SequenceRecord]], None] | None = None,
        on_apply_site_annotations: Callable[[int, list[SequenceAnnotation]], None] | None = None,
        on_send_to_pcr: Callable[[list[SequenceRecord]], None] | None = None,
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.records: list[SequenceRecord] = [r.clone() for r in records]
        self._initial_idx = (
            max(0, min(len(self.records) - 1, initial_record_idx))
            if self.records
            else 0
        )
        self._on_open_records = on_open_records
        self._on_append_records = on_append_records
        self._on_apply_site_annotations = on_apply_site_annotations
        self._on_send_to_pcr = on_send_to_pcr
        self.preferences = preferences or load_preferences()
        self._icon_actions: list[tuple[str, QAction]] = []
        self._child_windows: list[QMainWindow] = []

        self.detected_sites: list[DetectedSite] = []
        self.audit_issues: list[SiteAuditIssue] = []
        self.products: list[RecombinationProduct] = []
        self._seq_steps: list[str] = ["Flp", "Cre"]

        self._build_toolbar()
        self._build_ui()
        self._populate_records()
        self._rescan_current_record(auto_select_recombinase=True)
        self.run_simulation()

        self.setWindowTitle("PyBioEdit — Site-Specific Recombination (Cre / Flp / Dre / VCre)")
        self.resize(1160, 720)

    # ------------------------------------------------------------------
    # Toolbar & UI Layout
    # ------------------------------------------------------------------
    def _build_toolbar(self) -> None:
        tb = QToolBar("Recombination Toolbar", self)
        tb.setIconSize(QSize(18, 18))
        self.addToolBar(tb)

        tb.addWidget(QLabel(" Sequence:", tb))
        self.record_cb = QComboBox(tb)
        self.record_cb.setMinimumWidth(180)
        self.record_cb.currentIndexChanged.connect(self._on_record_changed)
        tb.addWidget(self.record_cb)

        tb.addSeparator()
        tb.addWidget(QLabel(" Mode:", tb))
        self.mode_cb = QComboBox(tb)
        for key, label in RECOMBINATION_MODES:
            self.mode_cb.addItem(label, key)
        self.mode_cb.currentIndexChanged.connect(self._on_mode_changed)
        tb.addWidget(self.mode_cb)

        tb.addSeparator()
        tb.addWidget(QLabel(" Arm Mismatches:", tb))
        self.mismatch_sb = QSpinBox(tb)
        self.mismatch_sb.setRange(0, 2)
        self.mismatch_sb.setValue(0)
        self.mismatch_sb.setToolTip(
            "Allowed mismatches in outer binding arms (core asymmetric spacer is always exact)."
        )
        self.mismatch_sb.valueChanged.connect(lambda _v: self._on_mismatch_changed())
        tb.addWidget(self.mismatch_sb)

        tb.addSeparator()
        run_act = QAction(
            get_qicon("seq.features", theme_name=self.preferences.ui_theme),
            "Run Recombination",
            self,
        )
        run_act.triggered.connect(self.run_simulation)
        self._icon_actions.append(("seq.features", run_act))
        tb.addAction(run_act)

    def _build_ui(self) -> None:
        central = QWidget(self)
        self.setCentralWidget(central)
        root = QVBoxLayout(central)
        root.setContentsMargins(6, 6, 6, 6)

        main_split = QSplitter(Qt.Orientation.Horizontal, central)
        root.addWidget(main_split, stretch=1)

        # ---- Left pane: Schematic, Detected Sites, Audit Alerts, Mode Controls ----
        left = QWidget(main_split)
        left.setMinimumWidth(380)
        left_lay = QVBoxLayout(left)
        left_lay.setContentsMargins(0, 0, 4, 0)
        left_lay.setSpacing(6)

        self.schematic = _QtSiteSchematicWidget(preferences=self.preferences, parent=left)
        left_lay.addWidget(self.schematic)

        sites_box = QGroupBox("Detected Recombination Sites", left)
        slay = QVBoxLayout(sites_box)
        slay.setContentsMargins(6, 6, 6, 6)
        slay.setSpacing(4)

        self.sites_table = QTableWidget(0, 6, sites_box)
        self.sites_table.setHorizontalHeaderLabels(
            ["Site", "Variant", "Recomb.", "Strand", "Coordinates", "Notes"]
        )
        self.sites_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.sites_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        shdr = self.sites_table.horizontalHeader()
        shdr.setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        shdr.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        shdr.setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        shdr.setSectionResizeMode(3, QHeaderView.ResizeMode.ResizeToContents)
        shdr.setSectionResizeMode(4, QHeaderView.ResizeMode.ResizeToContents)
        shdr.setSectionResizeMode(5, QHeaderView.ResizeMode.Stretch)
        slay.addWidget(self.sites_table, stretch=1)
        left_lay.addWidget(sites_box, stretch=1)

        # Annotation audit alert panel
        self.audit_box = QGroupBox("Site Annotation Audit", left)
        alay = QVBoxLayout(self.audit_box)
        alay.setContentsMargins(6, 6, 6, 6)
        alay.setSpacing(4)
        self.audit_text = QPlainTextEdit(self.audit_box)
        self.audit_text.setReadOnly(True)
        self.audit_text.setMaximumHeight(90)
        alay.addWidget(self.audit_text)

        audit_row = QHBoxLayout()
        self.fix_sites_btn = QPushButton("Fix / Annotate Sites on Input", self.audit_box)
        self.fix_sites_btn.setToolTip(
            "Correct strand/coordinate/variant inconsistencies and add missing recombination site annotations"
        )
        self.fix_sites_btn.clicked.connect(self.apply_corrected_site_annotations)
        audit_row.addWidget(self.fix_sites_btn)
        audit_row.addStretch(1)
        alay.addLayout(audit_row)
        left_lay.addWidget(self.audit_box)

        # Mode-specific reaction controls
        ctrl_box = QGroupBox("Reaction Settings", left)
        clay = QVBoxLayout(ctrl_box)
        clay.setContentsMargins(6, 6, 6, 6)
        clay.setSpacing(4)

        self.mode_stack = QStackedWidget(ctrl_box)
        self.mode_stack.addWidget(self._build_single_controls())
        self.mode_stack.addWidget(self._build_sequence_controls())
        self.mode_stack.addWidget(self._build_combinations_controls())
        self.mode_stack.addWidget(self._build_pairwise_controls())
        clay.addWidget(self.mode_stack)

        self.include_episome_chk = QCheckBox("Include excised circular episome(s)", ctrl_box)
        self.include_episome_chk.setChecked(False)
        clay.addWidget(self.include_episome_chk)
        left_lay.addWidget(ctrl_box)

        run_btn = QPushButton("Run Recombination", left)
        run_btn.setStyleSheet("font-weight: bold; padding: 6px;")
        run_btn.clicked.connect(self.run_simulation)
        left_lay.addWidget(run_btn)

        main_split.addWidget(left)

        # ---- Right pane: Predicted Products Table + Details + Output Actions ----
        right = QWidget(main_split)
        right_lay = QVBoxLayout(right)
        right_lay.setContentsMargins(4, 0, 0, 0)
        right_lay.setSpacing(6)

        right_split = QSplitter(Qt.Orientation.Vertical, right)
        right_lay.addWidget(right_split, stretch=1)

        prod_box = QGroupBox("Predicted Recombined Products", right_split)
        play = QVBoxLayout(prod_box)
        play.setContentsMargins(6, 6, 6, 6)
        self.products_table = QTableWidget(0, 7, prod_box)
        self.products_table.setHorizontalHeaderLabels(
            ["Product Name", "Recombinase(s)", "Event", "Topology", "Length (bp)", "Delta bp", "State"]
        )
        self.products_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.products_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.products_table.itemSelectionChanged.connect(self._on_product_selection_changed)
        phdr = self.products_table.horizontalHeader()
        phdr.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        phdr.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        phdr.setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        phdr.setSectionResizeMode(3, QHeaderView.ResizeMode.ResizeToContents)
        phdr.setSectionResizeMode(4, QHeaderView.ResizeMode.ResizeToContents)
        phdr.setSectionResizeMode(5, QHeaderView.ResizeMode.ResizeToContents)
        phdr.setSectionResizeMode(6, QHeaderView.ResizeMode.ResizeToContents)
        play.addWidget(self.products_table, stretch=1)
        right_split.addWidget(prod_box)

        detail_box = QGroupBox("Selected Product Details & Warnings", right_split)
        dlay = QVBoxLayout(detail_box)
        dlay.setContentsMargins(6, 6, 6, 6)
        self.detail_text = QPlainTextEdit(detail_box)
        self.detail_text.setReadOnly(True)
        dlay.addWidget(self.detail_text)
        right_split.addWidget(detail_box)
        right_split.setSizes([420, 170])

        # Output action bar
        act_row = QHBoxLayout()
        self.open_new_btn = QPushButton("Open Selected in New Window", right)
        self.open_new_btn.clicked.connect(self.open_selected_products)
        act_row.addWidget(self.open_new_btn)

        self.append_btn = QPushButton("Append to Current Alignment", right)
        self.append_btn.setEnabled(self._on_append_records is not None)
        self.append_btn.clicked.connect(self.append_selected_products)
        act_row.addWidget(self.append_btn)

        self.send_pcr_btn = QPushButton("Send Alleles to Virtual PCR...", right)
        self.send_pcr_btn.setToolTip(
            "Open Virtual PCR Genotyping pre-loaded with the input allele and selected recombined product(s)"
        )
        self.send_pcr_btn.clicked.connect(self.send_selected_to_virtual_pcr)
        act_row.addWidget(self.send_pcr_btn)

        act_row.addStretch(1)
        self.summary_lbl = QLabel("Ready", right)
        act_row.addWidget(self.summary_lbl)
        right_lay.addLayout(act_row)

        main_split.addWidget(right)
        main_split.setSizes([440, 720])

    def _build_single_controls(self) -> QWidget:
        w = QWidget(self)
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)

        form = QFormLayout()
        self.single_recomb_cb = QComboBox(w)
        for r in RECOMBINASE_ORDER:
            self.single_recomb_cb.addItem(r, r)
        form.addRow("Recombinase:", self.single_recomb_cb)
        lay.addLayout(form)

        self.single_intermediates_chk = QCheckBox(
            "Show partial / pairwise intermediates (e.g. 3-loxP, FLEx step 1)", w
        )
        self.single_intermediates_chk.setChecked(False)
        lay.addWidget(self.single_intermediates_chk)
        return w

    def _build_sequence_controls(self) -> QWidget:
        w = QWidget(self)
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)

        row = QHBoxLayout()
        self.seq_display_lbl = QLabel("Flp -> Cre", w)
        self.seq_display_lbl.setStyleSheet("font-weight: bold;")
        row.addWidget(QLabel("Order:", w))
        row.addWidget(self.seq_display_lbl, stretch=1)
        lay.addLayout(row)

        add_row = QHBoxLayout()
        self.seq_add_cb = QComboBox(w)
        for r in RECOMBINASE_ORDER:
            self.seq_add_cb.addItem(r, r)
        add_row.addWidget(self.seq_add_cb)
        b_add = QPushButton("+ Add Step", w)
        b_add.clicked.connect(self._seq_add_step)
        b_clr = QPushButton("Clear", w)
        b_clr.clicked.connect(self._seq_clear)
        b_flp_cre = QPushButton("Flp -> Cre", w)
        b_flp_cre.clicked.connect(lambda: self.set_recombinase_sequence(["Flp", "Cre"]))
        b_cre_flp = QPushButton("Cre -> Flp", w)
        b_cre_flp.clicked.connect(lambda: self.set_recombinase_sequence(["Cre", "Flp"]))
        add_row.addWidget(b_add)
        add_row.addWidget(b_clr)
        add_row.addWidget(b_flp_cre)
        add_row.addWidget(b_cre_flp)
        lay.addLayout(add_row)

        self.seq_intermediates_chk = QCheckBox("Emit intermediate alleles (e.g. Floxed + KO)", w)
        self.seq_intermediates_chk.setChecked(True)
        lay.addWidget(self.seq_intermediates_chk)
        return w

    def _build_combinations_controls(self) -> QWidget:
        w = QWidget(self)
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)
        lay.addWidget(QLabel("Evaluate single & combined outcomes for selected recombinases:", w))
        chk_row = QHBoxLayout()
        self.combo_chks: dict[str, QCheckBox] = {}
        for r in RECOMBINASE_ORDER:
            cb = QCheckBox(r, w)
            cb.setChecked(True)
            self.combo_chks[r] = cb
            chk_row.addWidget(cb)
        chk_row.addStretch(1)
        lay.addLayout(chk_row)
        return w

    def _build_pairwise_controls(self) -> QWidget:
        w = QWidget(self)
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)

        form = QFormLayout()
        self.pair_a_cb = QComboBox(w)
        self.pair_b_cb = QComboBox(w)
        form.addRow("Site A:", self.pair_a_cb)
        form.addRow("Site B:", self.pair_b_cb)
        lay.addLayout(form)

        self.pair_allow_lox72_chk = QCheckBox(
            "Allow low-activity lox72 site (high/prolonged Cre)", w
        )
        self.pair_allow_lox72_chk.setChecked(False)
        self.pair_allow_lox72_chk.setToolTip(LOX72_REVERSAL_NOTE)
        lay.addWidget(self.pair_allow_lox72_chk)
        return w

    # ------------------------------------------------------------------
    # State Helpers & Scanning
    # ------------------------------------------------------------------
    def _populate_records(self) -> None:
        self.record_cb.blockSignals(True)
        self.record_cb.clear()
        for idx, rec in enumerate(self.records):
            self.record_cb.addItem(f"{rec.name} ({rec.ungapped_length} bp, {rec.topology})", idx)
        if self.records:
            self.record_cb.setCurrentIndex(self._initial_idx)
        self.record_cb.blockSignals(False)

    def current_record_index(self) -> int:
        idx = self.record_cb.currentData()
        if isinstance(idx, int) and 0 <= idx < len(self.records):
            return idx
        return -1

    def current_record(self) -> SequenceRecord | None:
        idx = self.current_record_index()
        return self.records[idx] if 0 <= idx < len(self.records) else None

    def current_mode(self) -> str:
        return str(self.mode_cb.currentData() or "single")

    def set_mode(self, mode_key: str) -> None:
        idx = self.mode_cb.findData(mode_key)
        if idx >= 0:
            self.mode_cb.setCurrentIndex(idx)

    def set_recombinase_sequence(self, steps: Sequence[str]) -> None:
        self._seq_steps = [str(s) for s in steps if str(s) in RECOMBINASE_ORDER]
        self.seq_display_lbl.setText(" -> ".join(self._seq_steps) if self._seq_steps else "(empty)")

    def _seq_add_step(self) -> None:
        r = str(self.seq_add_cb.currentData() or "Cre")
        self._seq_steps.append(r)
        self.seq_display_lbl.setText(" -> ".join(self._seq_steps))

    def _seq_clear(self) -> None:
        self._seq_steps = []
        self.seq_display_lbl.setText("(empty)")

    def _on_record_changed(self, _idx: int) -> None:
        self._rescan_current_record(auto_select_recombinase=True)
        self.run_simulation()

    def _on_mode_changed(self, idx: int) -> None:
        if 0 <= idx < self.mode_stack.count():
            self.mode_stack.setCurrentIndex(idx)
        self.run_simulation()

    def _on_mismatch_changed(self) -> None:
        self._rescan_current_record(auto_select_recombinase=False)
        self.run_simulation()

    def _rescan_current_record(self, *, auto_select_recombinase: bool = False) -> None:
        rec = self.current_record()
        if rec is None:
            self.detected_sites = []
            self.audit_issues = []
            self.schematic.set_data(0, "linear", [])
            self.sites_table.setRowCount(0)
            self.audit_box.setVisible(False)
            return

        max_mm = int(self.mismatch_sb.value())
        sites, issues = audit_recombination_annotations(rec, max_arm_mismatches=max_mm)
        self.detected_sites = sites
        self.audit_issues = issues
        self.schematic.set_data(rec.ungapped_length, rec.topology, sites)

        # Populate Detected Sites table
        self.sites_table.setRowCount(len(sites))
        for r, site in enumerate(sites):
            coord_str = f"{site.start}..{site.end}" + (" (wrap)" if site.wraps_origin else "")
            notes: list[str] = []
            if site.is_low_activity:
                notes.append("Low activity (lox72)")
            if site.mismatches:
                notes.append(f"{site.mismatches} arm mm")
            vals = [
                site.site_id,
                site.motif_name,
                site.recombinase,
                site.strand,
                coord_str,
                "; ".join(notes) or "Exact",
            ]
            for c, txt in enumerate(vals):
                self.sites_table.setItem(r, c, QTableWidgetItem(txt))

        # Populate Explicit Pairwise selectors
        self.pair_a_cb.blockSignals(True)
        self.pair_b_cb.blockSignals(True)
        self.pair_a_cb.clear()
        self.pair_b_cb.clear()
        for idx, site in enumerate(sites):
            lbl = f"{site.site_id} ({site.motif_name}, {site.strand}, {site.start}..{site.end})"
            self.pair_a_cb.addItem(lbl, idx)
            self.pair_b_cb.addItem(lbl, idx)
        # Pre-pick first compatible pair
        picked_pair = False
        for i in range(len(sites)):
            for j in range(i + 1, len(sites)):
                if are_sites_compatible(sites[i], sites[j], allow_low_activity=False):
                    self.pair_a_cb.setCurrentIndex(i)
                    self.pair_b_cb.setCurrentIndex(j)
                    picked_pair = True
                    break
            if picked_pair:
                break
        if not picked_pair and len(sites) >= 2:
            self.pair_a_cb.setCurrentIndex(0)
            self.pair_b_cb.setCurrentIndex(1)
        self.pair_a_cb.blockSignals(False)
        self.pair_b_cb.blockSignals(False)

        # Populate Audit Alert Box
        if issues:
            lines: list[str] = []
            err_n = sum(1 for i in issues if i.severity == "error")
            warn_n = sum(1 for i in issues if i.severity == "warning")
            info_n = sum(1 for i in issues if i.severity == "info")
            for issue in issues:
                tag = issue.severity.upper()
                lines.append(f"[{tag}] {issue.message}")
            self.audit_text.setPlainText("\n".join(lines))
            self.audit_box.setTitle(
                f"Site Annotation Audit ({err_n} error(s), {warn_n} warning(s), {info_n} unannotated)"
            )
            self.audit_box.setVisible(True)
            self.fix_sites_btn.setEnabled(bool(sites))
        else:
            self.audit_box.setVisible(False)

        # Auto-select active recombinase(s) based on detected sites
        if auto_select_recombinase:
            active_recomb = [
                r
                for r in RECOMBINASE_ORDER
                if sum(1 for s in sites if s.recombinase == r and not s.is_low_activity) >= 2
            ]
            if active_recomb:
                idx_r = self.single_recomb_cb.findData(active_recomb[0])
                if idx_r >= 0:
                    self.single_recomb_cb.setCurrentIndex(idx_r)
                for r, cb in self.combo_chks.items():
                    cb.setChecked(r in active_recomb)
                if len(active_recomb) >= 2:
                    # Default ordered sequence prefers Flp -> Cre when both present (classic cKO)
                    if "Flp" in active_recomb and "Cre" in active_recomb:
                        ordered = ["Flp", "Cre"] + [r for r in active_recomb if r not in ("Flp", "Cre")]
                    else:
                        ordered = list(active_recomb)
                    self.set_recombinase_sequence(ordered)

    def apply_corrected_site_annotations(self) -> None:
        """Apply corrected & newly detected Recombination Site annotations to the active record."""
        idx = self.current_record_index()
        rec = self.current_record()
        if rec is None or idx < 0:
            return
        max_mm = int(self.mismatch_sb.value())
        corrected = build_corrected_site_annotations(rec, max_arm_mismatches=max_mm)
        rec.annotations = [a.clone() for a in corrected]
        if self._on_apply_site_annotations is not None:
            self._on_apply_site_annotations(idx, [a.clone() for a in corrected])
        self._rescan_current_record(auto_select_recombinase=False)
        self.statusBar().showMessage(
            f"Updated recombination site annotations on '{rec.name}' ({len(self.detected_sites)} site(s)).",
            5000,
        )

    # ------------------------------------------------------------------
    # Simulation Execution & Results Display
    # ------------------------------------------------------------------
    def run_simulation(self) -> list[RecombinationProduct]:
        """Run the selected recombination mode and populate the products table."""
        rec = self.current_record()
        self.products = []
        status_note = ""

        if rec is not None:
            mode = self.current_mode()
            max_mm = int(self.mismatch_sb.value())
            inc_epi = bool(self.include_episome_chk.isChecked())

            if mode == "single":
                recomb = str(self.single_recomb_cb.currentData() or "Cre")
                self.products = simulate_recombination(
                    rec,
                    recomb,
                    include_intermediates=bool(self.single_intermediates_chk.isChecked()),
                    include_episome=inc_epi,
                    max_arm_mismatches=max_mm,
                )
                if not self.products:
                    status_note = f"No compatible active {recomb} site pair detected."

            elif mode == "sequence":
                if self._seq_steps:
                    self.products = simulate_recombination_sequence(
                        rec,
                        self._seq_steps,
                        include_intermediates=bool(self.seq_intermediates_chk.isChecked()),
                        include_episome=inc_epi,
                        max_arm_mismatches=max_mm,
                    )
                    if not self.products:
                        status_note = "No recombination occurred along the selected sequence."
                else:
                    status_note = "Add at least one recombinase step."

            elif mode == "combinations":
                chosen = [r for r in RECOMBINASE_ORDER if self.combo_chks[r].isChecked()]
                if chosen:
                    self.products = simulate_recombination_combinations(
                        rec,
                        recombinases=chosen,
                        include_episome=inc_epi,
                        max_arm_mismatches=max_mm,
                    )
                    if not self.products:
                        status_note = "No compatible recombination pairs found for selected recombinases."
                else:
                    status_note = "Check at least one recombinase."

            elif mode == "pairwise":
                ia = self.pair_a_cb.currentData()
                ib = self.pair_b_cb.currentData()
                allow_low = bool(self.pair_allow_lox72_chk.isChecked())
                if (
                    isinstance(ia, int)
                    and isinstance(ib, int)
                    and 0 <= ia < len(self.detected_sites)
                    and 0 <= ib < len(self.detected_sites)
                    and ia != ib
                ):
                    sa, sb = self.detected_sites[ia], self.detected_sites[ib]
                    if are_sites_compatible(sa, sb, allow_low_activity=allow_low):
                        main_p, epi_p = recombine_site_pair(
                            rec,
                            sa,
                            sb,
                            include_episome=inc_epi,
                            allow_low_activity=allow_low,
                        )
                        self.products = [main_p] + ([epi_p] if epi_p is not None else [])
                    else:
                        status_note = (
                            f"{sa.site_id} ({sa.motif_name}) and {sb.site_id} ({sb.motif_name}) "
                            "are not compatible."
                        )
                else:
                    status_note = "Select two distinct compatible sites."

        self._populate_products_table(status_note)
        return list(self.products)

    def _populate_products_table(self, status_note: str) -> None:
        self.products_table.setRowCount(len(self.products))
        for r, prod in enumerate(self.products):
            state = "Episome" if prod.is_episome else ("Terminal" if prod.is_terminal else "Intermediate")
            path_str = " -> ".join(prod.recombinase_path)
            delta_str = f"{prod.delta_bp:+d}" if not prod.is_episome else f"{prod.record.ungapped_length} bp"
            vals = [
                prod.name,
                path_str,
                prod.event_type,
                prod.record.topology,
                str(prod.record.ungapped_length),
                delta_str,
                state,
            ]
            for c, txt in enumerate(vals):
                self.products_table.setItem(r, c, QTableWidgetItem(txt))

        if self.products:
            self.products_table.clearSelection()
            self.products_table.selectRow(0)
            self._on_product_selection_changed()
        else:
            self.detail_text.setPlainText(status_note or "No recombined products generated.")

        n_sites = len(self.detected_sites)
        n_prods = len(self.products)
        parts = [f"{n_sites} site(s)", f"{n_prods} product(s)"]
        if status_note:
            parts.append(status_note)
        summary = " | ".join(parts)
        self.summary_lbl.setText(summary)
        self.statusBar().showMessage(summary)

    def _on_product_selection_changed(self) -> None:
        rows = sorted({idx.row() for idx in self.products_table.selectedIndexes()})
        if not rows or not (0 <= rows[0] < len(self.products)):
            return
        prod = self.products[rows[0]]
        lines = [
            f"Product: {prod.name} ({prod.record.ungapped_length:,} bp, {prod.record.topology})",
            f"Event: {prod.event_type} via {' -> '.join(prod.recombinase_path)}",
            "",
            "Reaction Steps:",
        ]
        for idx, step in enumerate(prod.steps, start=1):
            lines.append(f"  {idx}. {step}")
        if prod.warnings:
            lines.append("")
            lines.append("Warnings / Biological Notes:")
            for w in prod.warnings:
                lines.append(f"  ! {w}")
        lines.append("")
        lines.append(f"Propagated Annotations ({len(prod.record.annotations)}):")
        for ann in prod.record.annotations[:12]:
            lines.append(
                f"  - {ann.name or ann.label} [{ann.category}, {ann.strand or '*'}] {ann.start}..{ann.end}"
            )
        if len(prod.record.annotations) > 12:
            lines.append(f"  ... (+{len(prod.record.annotations) - 12} more)")
        self.detail_text.setPlainText("\n".join(lines))

    # ------------------------------------------------------------------
    # Output & Handoff Actions
    # ------------------------------------------------------------------
    def _selected_product_records(self) -> list[SequenceRecord]:
        rows = sorted({idx.row() for idx in self.products_table.selectedIndexes()})
        if not rows and len(self.products) == 1:
            rows = [0]
        return [self.products[r].record.clone() for r in rows if 0 <= r < len(self.products)]

    def open_selected_products(self) -> None:
        recs = self._selected_product_records()
        if not recs:
            QMessageBox.information(self, "No Selection", "Select one or more product rows first.")
            return
        title = recs[0].name if len(recs) == 1 else f"Recombined Products ({len(recs)})"
        if self._on_open_records is not None:
            self._on_open_records(recs, title)
            self.statusBar().showMessage(f"Opened {len(recs)} product(s) in PyBioEdit.", 4000)

    def append_selected_products(self) -> None:
        recs = self._selected_product_records()
        if not recs:
            QMessageBox.information(self, "No Selection", "Select one or more product rows first.")
            return
        if self._on_append_records is not None:
            self._on_append_records(recs)
            self.statusBar().showMessage(f"Appended {len(recs)} product(s) to current alignment.", 4000)

    def send_selected_to_virtual_pcr(self) -> None:
        """Open Virtual PCR Genotyping pre-loaded with input allele + selected recombined product(s)."""
        src = self.current_record()
        selected = self._selected_product_records()
        if not selected and self.products:
            selected = [p.record.clone() for p in self.products if not p.is_episome]
        alleles: list[SequenceRecord] = []
        if src is not None:
            alleles.append(src.clone())
        alleles.extend(selected)
        if not alleles:
            QMessageBox.information(self, "No Alleles", "No sequences available to send to Virtual PCR.")
            return
        if self._on_send_to_pcr is not None:
            self._on_send_to_pcr(alleles)
            self.statusBar().showMessage(f"Sent {len(alleles)} allele(s) to Virtual PCR.", 4000)
            return

        from .pcr_window import QtVirtualPcrWindow

        win = QtVirtualPcrWindow(
            records=alleles,
            open_window_records=alleles,
            initial_record_idx=0,
            on_open_records=self._on_open_records,
            preferences=self.preferences,
            parent=None,
        )
        if len(alleles) >= 2:
            win.set_workflow_mode("genotyping")
        win.show()
        self._pcr_win = win
        self._child_windows.append(win)
        win.destroyed.connect(
            lambda _obj=None, _w=win: self._child_windows.remove(_w) if _w in self._child_windows else None
        )

    def refresh_icons(self, preferences: UserPreferences | None = None) -> None:
        if preferences is not None:
            self.preferences = preferences
            self.schematic.preferences = preferences
            self.schematic.update()
        for key, act in self._icon_actions:
            act.setIcon(get_qicon(key, theme_name=self.preferences.ui_theme))
