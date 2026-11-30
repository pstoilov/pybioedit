"""PySide6 Compare Two Sequences by Restriction Digest Window."""

from __future__ import annotations

import csv

from PySide6.QtCore import QSize, Qt
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QToolBar,
    QVBoxLayout,
    QWidget,
)

from ..config.preferences import UserPreferences, load_preferences
from ..io.gel_export import render_gel_svg
from ..models import (
    DiagnosticDigestSuggestion,
    GelSimulationConfig,
    SequenceRecord,
    build_digest_gel_lanes,
    build_ladder_lane,
    digest_sequence_with_fragments,
    get_all_ladders,
    scan_restriction_enzymes,
    suggest_diagnostic_digests,
)
from .enzyme_selector import QtEnzymeSelectorDialog
from .gel_canvas import QtCustomLadderDialog, QtGelCanvas
from .icons import get_qicon


class QtDigestCompareWindow(QMainWindow):
    """Compare two sequences by suggesting up to 3 diagnostic single/double digests with paired gel simulation."""

    def __init__(
        self,
        records: list[SequenceRecord],
        initial_idx_a: int = 0,
        initial_idx_b: int = 1,
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.records: list[SequenceRecord] = list(records)
        self.preferences = preferences or load_preferences()
        self._icon_actions: list[tuple[str, QAction]] = []

        self._idx_a = max(0, min(len(self.records) - 1, initial_idx_a)) if self.records else 0
        self._idx_b = (
            max(0, min(len(self.records) - 1, initial_idx_b))
            if len(self.records) > 1
            else self._idx_a
        )
        self._custom_pool: set[str] | None = None
        self._ladders = get_all_ladders()
        self.gel_config = GelSimulationConfig()

        self.suggestions: list[DiagnosticDigestSuggestion] = []
        self._checked_rows: set[int] = set()
        self._populating_table: bool = False
        self._pool_desc: str = ""

        self._build_ui()
        self._build_toolbar()
        self.run_comparison()

        self.setWindowTitle("PyBioEdit (Qt) — Compare Sequences by Restriction Digest")
        self.resize(1100, 740)

    def _build_ui(self) -> None:
        central = QWidget(self)
        self.setCentralWidget(central)
        root = QVBoxLayout(central)
        root.setContentsMargins(6, 6, 6, 6)

        # Sequence A & B selection bar
        seq_row = QHBoxLayout()
        seq_row.addWidget(QLabel("Sequence A:", central))
        self.seq_a_cb = QComboBox(central)
        seq_row.addWidget(self.seq_a_cb, stretch=1)

        seq_row.addWidget(QLabel("Sequence B:", central))
        self.seq_b_cb = QComboBox(central)
        seq_row.addWidget(self.seq_b_cb, stretch=1)

        for idx, rec in enumerate(self.records):
            lbl = f"{rec.name} ({rec.ungapped_length} bp, {rec.topology})"
            self.seq_a_cb.addItem(lbl, idx)
            self.seq_b_cb.addItem(lbl, idx)

        if self.records:
            self.seq_a_cb.setCurrentIndex(self._idx_a)
            self.seq_b_cb.setCurrentIndex(self._idx_b)

        self.seq_a_cb.currentIndexChanged.connect(self._on_seq_changed)
        self.seq_b_cb.currentIndexChanged.connect(self._on_seq_changed)

        suggest_btn = QPushButton("Suggest Digests", central)
        suggest_btn.clicked.connect(self.run_comparison)
        seq_row.addWidget(suggest_btn)
        root.addLayout(seq_row)

        # Pool info & custom digest row
        pool_row = QHBoxLayout()
        self.pool_lbl = QLabel("Pool: Auto", central)
        pool_row.addWidget(self.pool_lbl, stretch=1)

        cust_pool_btn = QPushButton("Customize Pool...", central)
        cust_pool_btn.clicked.connect(self.open_custom_pool_selector)
        pool_row.addWidget(cust_pool_btn)

        reset_pool_btn = QPushButton("Auto Pool", central)
        reset_pool_btn.setToolTip("Reset to adaptive commercial >=6 bp (+5/+4 bp fallback on short sequences)")
        reset_pool_btn.clicked.connect(self.reset_auto_pool)
        pool_row.addWidget(reset_pool_btn)

        add_custom_btn = QPushButton("+ Add Custom Digest...", central)
        add_custom_btn.clicked.connect(self.add_custom_digest)
        pool_row.addWidget(add_custom_btn)
        root.addLayout(pool_row)

        # Uncut circular notice banner (for any custom digest that leaves a circular sequence uncut)
        self.uncut_notice_lbl = QLabel("", central)
        self.uncut_notice_lbl.setWordWrap(True)
        self.uncut_notice_lbl.setStyleSheet(
            "QLabel { background-color: #fff3cd; color: #5d4037; padding: 6px 10px; "
            "border: 1px solid #ffca28; border-radius: 3px; font-weight: bold; }"
        )
        self.uncut_notice_lbl.setVisible(False)
        root.addWidget(self.uncut_notice_lbl)

        # Vertical splitter: Suggested Digests table (top) + Paired Gel Canvas (bottom)
        splitter = QSplitter(Qt.Orientation.Vertical, central)
        root.addWidget(splitter, stretch=1)

        self.sug_table = QTableWidget(0, 5, splitter)
        self.sug_table.setHorizontalHeaderLabels(
            ["Show", "Digest", "Seq A Fragments (bp)", "Seq B Fragments (bp)", "Separation"]
        )
        self.sug_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.sug_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.sug_table.itemChanged.connect(self._on_sug_table_item_changed)
        splitter.addWidget(self.sug_table)

        self.gel_canvas = QtGelCanvas(parent=splitter)
        splitter.addWidget(self.gel_canvas)
        splitter.setSizes([200, 460])

    def _build_toolbar(self) -> None:
        tb = QToolBar("Compare Digest Toolbar", self)
        tb.setIconSize(QSize(18, 18))
        self.addToolBar(tb)

        tb.addWidget(QLabel(" Ladder:", tb))
        self.ladder_cb = QComboBox(tb)
        self._populate_ladder_combo()
        self.ladder_cb.currentTextChanged.connect(self._refresh_gel)
        tb.addWidget(self.ladder_cb)

        lad_mgr_btn = QPushButton("...", tb)
        lad_mgr_btn.setMaximumWidth(30)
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
        self.conc_sb.valueChanged.connect(self.run_comparison)
        tb.addWidget(self.conc_sb)

        tb.addSeparator()
        self.dark_gel_chk = QCheckBox("Dark UV", tb)
        self.dark_gel_chk.setChecked(True)
        self.dark_gel_chk.toggled.connect(self._refresh_gel)
        tb.addWidget(self.dark_gel_chk)

        self.labels_chk = QCheckBox("Labels", tb)
        self.labels_chk.setChecked(True)
        self.labels_chk.toggled.connect(self._refresh_gel)
        tb.addWidget(self.labels_chk)

        tb.addSeparator()
        exp_svg = QAction(
            get_qicon("file.export", theme_name=self.preferences.ui_theme),
            "Export Gel SVG...",
            self,
        )
        exp_svg.triggered.connect(self.export_gel_svg)
        self._icon_actions.append(("file.export", exp_svg))
        tb.addAction(exp_svg)

        exp_csv = QAction(
            get_qicon("file.save", theme_name=self.preferences.ui_theme),
            "Export Table CSV...",
            self,
        )
        exp_csv.triggered.connect(self.export_table_csv)
        self._icon_actions.append(("file.save", exp_csv))
        tb.addAction(exp_csv)

    def refresh_icons(self, preferences: UserPreferences | None = None) -> None:
        if preferences is not None:
            self.preferences = preferences
        for key, act in self._icon_actions:
            act.setIcon(get_qicon(key, theme_name=self.preferences.ui_theme))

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

    def _on_seq_changed(self) -> None:
        self._idx_a = int(self.seq_a_cb.currentData() or 0)
        self._idx_b = int(self.seq_b_cb.currentData() or 0)
        self.run_comparison()

    def open_ladder_manager(self) -> None:
        dlg = QtCustomLadderDialog(parent=self)
        dlg.exec()
        self._populate_ladder_combo()
        self._refresh_gel()

    def open_custom_pool_selector(self) -> None:
        if not self.records:
            return
        dlg = QtEnzymeSelectorDialog(
            self.records[self._idx_a],
            initial_selected=self._custom_pool,
            deduplicate_isoschizomers=True,
            parent=self,
        )
        if dlg.exec() == QDialog.DialogCode.Accepted and dlg.selected_enzymes:
            self._custom_pool = dlg.selected_enzymes
            self.run_comparison()

    def reset_auto_pool(self) -> None:
        self._custom_pool = None
        self.run_comparison()

    def add_custom_digest(self) -> None:
        if len(self.records) < 1:
            return
        dlg = QtEnzymeSelectorDialog(
            self.records[self._idx_a],
            initial_selected=set(),
            deduplicate_isoschizomers=True,
            parent=self,
        )
        if dlg.exec() != QDialog.DialogCode.Accepted or not dlg.selected_enzymes:
            return
        enz_tuple = tuple(sorted(dlg.selected_enzymes, key=lambda s: s.lower()))
        rec_a = self.records[self._idx_a]
        rec_b = self.records[self._idx_b]
        scan_a = scan_restriction_enzymes(rec_a, deduplicate_isoschizomers=True)
        scan_b = scan_restriction_enzymes(rec_b, deduplicate_isoschizomers=True)
        da = digest_sequence_with_fragments(rec_a, enz_tuple, scan=scan_a)
        db = digest_sequence_with_fragments(rec_b, enz_tuple, scan=scan_b)
        from ..models.restriction import _migration_pattern_distance

        sep = _migration_pattern_distance(
            [f.length_bp for f in da.fragments],
            [f.length_bp for f in db.fragments],
            concentration_pct=float(self.conc_sb.value()),
        )
        sug = DiagnosticDigestSuggestion(
            enzymes=enz_tuple,
            digest_a=da,
            digest_b=db,
            separation_score=sep,
            tier_label="Custom",
        )
        self.suggestions.append(sug)
        self._checked_rows.add(len(self.suggestions) - 1)
        self._populate_suggestions_table()
        self._refresh_gel()

    def run_comparison(self) -> None:
        if len(self.records) < 2:
            self.suggestions = []
            self._checked_rows = set()
            self._pool_desc = "Need at least 2 sequences"
            self.pool_lbl.setText(self._pool_desc)
            self._populate_suggestions_table()
            self._refresh_gel()
            return

        rec_a = self.records[self._idx_a]
        rec_b = self.records[self._idx_b]
        sugs, pool_desc = suggest_diagnostic_digests(
            rec_a,
            rec_b,
            concentration_pct=float(self.conc_sb.value()),
            max_suggestions=3,
            custom_enzyme_pool=self._custom_pool,
        )
        self.suggestions = sugs
        self._pool_desc = pool_desc
        self.pool_lbl.setText(f"Pool: {pool_desc}")
        # Check all suggested digests by default (up to 3)
        self._checked_rows = set(range(len(self.suggestions)))
        self._populate_suggestions_table()
        self._refresh_gel()
        self.statusBar().showMessage(
            f"Found {len(self.suggestions)} diagnostic digest(s) distinguishing '{rec_a.name}' and '{rec_b.name}'"
        )

    def _populate_suggestions_table(self) -> None:
        self._populating_table = True
        try:
            self.sug_table.setRowCount(len(self.suggestions))
            for r_i, sug in enumerate(self.suggestions):
                chk = QTableWidgetItem("")
                chk.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
                chk.setCheckState(
                    Qt.CheckState.Checked if r_i in self._checked_rows else Qt.CheckState.Unchecked
                )
                self.sug_table.setItem(r_i, 0, chk)

                sa_str = (
                    "Uncut (circular)"
                    if sug.digest_a.is_uncut_circular
                    else ", ".join(str(x) for x in sug.sizes_a)
                )
                sb_str = (
                    "Uncut (circular)"
                    if sug.digest_b.is_uncut_circular
                    else ", ".join(str(x) for x in sug.sizes_b)
                )
                qual = "High" if sug.separation_score >= 0.18 else ("Med" if sug.separation_score >= 0.08 else "Low")
                sep_str = f"{qual} (Δ{sug.separation_score:.2f})"
                for c_i, val in enumerate((sug.digest_label, sa_str, sb_str, sep_str), start=1):
                    self.sug_table.setItem(r_i, c_i, QTableWidgetItem(val))
            self.sug_table.resizeColumnsToContents()
        finally:
            self._populating_table = False

    def _on_sug_table_item_changed(self, item: QTableWidgetItem) -> None:
        if self._populating_table or item.column() != 0:
            return
        r = item.row()
        if item.checkState() == Qt.CheckState.Checked:
            self._checked_rows.add(r)
        else:
            self._checked_rows.discard(r)
        self._refresh_gel()

    def _refresh_gel(self) -> None:
        self.gel_config = GelSimulationConfig(
            concentration_pct=float(self.conc_sb.value()),
            matrix_type="agarose_dna",
            detection_method="stain",
            dark_uv_style=bool(self.dark_gel_chk.isChecked()),
            show_band_labels=bool(self.labels_chk.isChecked()),
            ladder_name=self.ladder_cb.currentText() or "NEB 1 kb Plus",
        )
        ladder = self._ladders.get(self.gel_config.ladder_name) or next(iter(self._ladders.values()))
        lanes = [build_ladder_lane(ladder)]
        skipped_all: list[str] = []

        for r_i in sorted(self._checked_rows):
            if not (0 <= r_i < len(self.suggestions)):
                continue
            sug = self.suggestions[r_i]
            pair_lanes, skipped = build_digest_gel_lanes(
                [sug.digest_a, sug.digest_b],
                detection_method="stain",
            )
            for pl in pair_lanes:
                pl.group_label = sug.digest_label
                lanes.append(pl)
            for s_name in skipped:
                skipped_all.append(f"{s_name} ({sug.digest_label})")

        if skipped_all:
            self.uncut_notice_lbl.setText(
                f"Uncut circular DNA ({', '.join(skipped_all)}) is not shown on the gel, "
                "because its migration cannot be predicted and will vary with supercoiling."
            )
            self.uncut_notice_lbl.setVisible(True)
        else:
            self.uncut_notice_lbl.setVisible(False)

        self.gel_canvas.set_data(lanes, self.gel_config)

    def export_gel_svg(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Comparison Gel SVG", "digest_comparison_gel.svg", "SVG (*.svg)"
        )
        if not path:
            return
        try:
            svg = render_gel_svg(
                self.gel_canvas.lanes,
                config=self.gel_config,
                title="Restriction Digest Comparison",
            )
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(svg)
            self.statusBar().showMessage(f"Exported gel SVG to {path}")
        except Exception as exc:
            QMessageBox.critical(self, "SVG Export Error", str(exc))

    def export_table_csv(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Digest Comparison CSV", "digest_comparison.csv", "CSV (*.csv)"
        )
        if not path:
            return
        try:
            with open(path, "w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh)
                writer.writerow(["Digest", "SeqA_Fragments_bp", "SeqB_Fragments_bp", "Separation"])
                for r in range(self.sug_table.rowCount()):
                    writer.writerow([
                        self.sug_table.item(r, c).text() if self.sug_table.item(r, c) else ""
                        for c in range(1, 5)
                    ])
            self.statusBar().showMessage(f"Exported comparison table to {path}")
        except Exception as exc:
            QMessageBox.critical(self, "CSV Export Error", str(exc))
