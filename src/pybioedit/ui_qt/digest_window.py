"""PySide6 Restriction Digest & Simulated Gel Electrophoresis Window."""

from __future__ import annotations

import csv

from PySide6.QtCore import QSize, Qt
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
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
    DETECTION_METHOD_LABELS,
    DigestResult,
    GelSimulationConfig,
    SequenceRecord,
    build_digest_gel_lanes,
    band_resolution_status,
    build_ladder_lane,
    digest_sequence_with_fragments,
    filter_enzymes_by_category,
    get_all_ladders,
    scan_restriction_enzymes,
)
from .enzyme_selector import QtEnzymeSelectorDialog
from .gel_canvas import QtCustomLadderDialog, QtGelCanvas
from .icons import get_qicon


class _QtSequenceMultiSelectDialog(QDialog):
    """Simple multi-select dialog to choose one or more sequences to digest."""

    def __init__(
        self,
        records: list[SequenceRecord],
        selected_indices: set[int],
        parent=None,
    ):
        super().__init__(parent)
        self.setWindowTitle("Select Sequences to Digest")
        self.resize(440, 340)
        lay = QVBoxLayout(self)
        self.list_w = QListWidget(self)
        for idx, rec in enumerate(records):
            item = QListWidgetItem(f"{rec.name} ({rec.ungapped_length} bp, {rec.topology})")
            item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(
                Qt.CheckState.Checked if idx in selected_indices else Qt.CheckState.Unchecked
            )
            self.list_w.addItem(item)
        lay.addWidget(self.list_w, stretch=1)

        row = QHBoxLayout()
        all_b = QPushButton("Select All", self)
        all_b.clicked.connect(lambda: self._set_all(True))
        none_b = QPushButton("Clear", self)
        none_b.clicked.connect(lambda: self._set_all(False))
        row.addWidget(all_b)
        row.addWidget(none_b)
        row.addStretch(1)
        lay.addLayout(row)

        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
            self,
        )
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    def _set_all(self, checked: bool) -> None:
        st = Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked
        for i in range(self.list_w.count()):
            self.list_w.item(i).setCheckState(st)

    @property
    def selected_indices(self) -> list[int]:
        return [
            i
            for i in range(self.list_w.count())
            if self.list_w.item(i).checkState() == Qt.CheckState.Checked
        ]


class QtRestrictionDigestWindow(QMainWindow):
    """Multi-sequence Restriction Digest analyzer with simulated gel electrophoresis."""

    def __init__(
        self,
        records: list[SequenceRecord],
        initial_selected_indices: list[int] | None = None,
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.records: list[SequenceRecord] = list(records)
        self.preferences = preferences or load_preferences()
        self._icon_actions: list[tuple[str, QAction]] = []

        if initial_selected_indices:
            self.selected_seq_indices: list[int] = [
                i for i in initial_selected_indices if 0 <= i < len(self.records)
            ]
        else:
            self.selected_seq_indices = [0] if self.records else []

        self._deduplicate_isoschizomers: bool = True
        self.selected_enzymes: set[str] = set()
        if self.selected_seq_indices:
            first_scan = scan_restriction_enzymes(
                self.records[self.selected_seq_indices[0]],
                deduplicate_isoschizomers=self._deduplicate_isoschizomers,
            )
            uniq = filter_enzymes_by_category(first_scan, "unique")
            if uniq:
                self.selected_enzymes = set(uniq[:2])

        self._ladders = get_all_ladders()
        self.gel_config = GelSimulationConfig()
        self.digest_results: list[DigestResult] = []
        self._skipped_uncut_circular: list[str] = []
        self._table_row_band_key: list[tuple[int, int] | None] = []

        self._build_ui()
        self._build_toolbar()
        self.recompute_digest()

        self.setWindowTitle("PyBioEdit (Qt) — Restriction Digest & Gel Simulation")
        self.resize(1120, 700)

    def _build_ui(self) -> None:
        central = QWidget(self)
        self.setCentralWidget(central)
        root = QVBoxLayout(central)
        root.setContentsMargins(6, 6, 6, 6)

        # Conditional Southern blot probe bar
        self.probe_bar = QWidget(central)
        probe_lay = QHBoxLayout(self.probe_bar)
        probe_lay.setContentsMargins(0, 0, 0, 0)
        probe_lay.addWidget(QLabel("Southern Probe (5'->3'):", self.probe_bar))
        self.probe_ed = QLineEdit(self.probe_bar)
        self.probe_ed.setPlaceholderText("Enter DNA probe sequence (A/C/G/T)...")
        self.probe_ed.returnPressed.connect(self.recompute_digest)
        probe_lay.addWidget(self.probe_ed, stretch=1)
        apply_probe_btn = QPushButton("Apply Probe", self.probe_bar)
        apply_probe_btn.clicked.connect(self.recompute_digest)
        probe_lay.addWidget(apply_probe_btn)
        self.probe_bar.setVisible(False)
        root.addWidget(self.probe_bar)

        # Uncut circular DNA notice banner (hidden unless uncut circular sequences exist)
        self.uncut_notice_lbl = QLabel("", central)
        self.uncut_notice_lbl.setWordWrap(True)
        self.uncut_notice_lbl.setStyleSheet(
            "QLabel { background-color: #fff3cd; color: #5d4037; padding: 6px 10px; "
            "border: 1px solid #ffca28; border-radius: 3px; font-weight: bold; }"
        )
        self.uncut_notice_lbl.setVisible(False)
        root.addWidget(self.uncut_notice_lbl)

        # Main horizontal splitter: Gel Canvas (left) + Fragments Table & Details (right)
        splitter = QSplitter(Qt.Orientation.Horizontal, central)
        root.addWidget(splitter, stretch=1)

        self.gel_canvas = QtGelCanvas(parent=splitter)
        self.gel_canvas.band_selected.connect(self._on_gel_band_selected)
        splitter.addWidget(self.gel_canvas)

        right_w = QWidget(splitter)
        right_lay = QVBoxLayout(right_w)
        right_lay.setContentsMargins(4, 0, 0, 0)

        self.frag_hdr_lbl = QLabel("Digest Fragments", right_w)
        right_lay.addWidget(self.frag_hdr_lbl)

        self.frag_table = QTableWidget(0, 6, right_w)
        self.frag_table.setHorizontalHeaderLabels(
            ["Sequence", "#", "Size (bp)", "Coordinates", "Ends", "Rel. Intensity"]
        )
        self.frag_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.frag_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.frag_table.itemSelectionChanged.connect(self._on_table_row_selected)
        right_lay.addWidget(self.frag_table, stretch=1)

        self.detail_lbl = QLabel("Click a band on the gel or a row in the table for details.", right_w)
        self.detail_lbl.setWordWrap(True)
        right_lay.addWidget(self.detail_lbl)

        splitter.addWidget(right_w)
        splitter.setSizes([580, 520])

    def _build_toolbar(self) -> None:
        tb = QToolBar("Restriction Digest Toolbar", self)
        tb.setIconSize(QSize(18, 18))
        self.addToolBar(tb)

        self.seq_btn = QPushButton("Sequences (0)...", tb)
        self.seq_btn.clicked.connect(self.open_sequence_selector)
        tb.addWidget(self.seq_btn)

        self.enz_btn = QPushButton("Enzymes (0)...", tb)
        self.enz_btn.clicked.connect(self.open_enzyme_selector)
        tb.addWidget(self.enz_btn)

        tb.addSeparator()
        tb.addWidget(QLabel(" Ladder:", tb))
        self.ladder_cb = QComboBox(tb)
        self._populate_ladder_combo()
        self.ladder_cb.currentTextChanged.connect(self._on_controls_changed)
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
        self.conc_sb.valueChanged.connect(self._on_controls_changed)
        tb.addWidget(self.conc_sb)

        tb.addSeparator()
        tb.addWidget(QLabel(" Detection:", tb))
        self.detect_cb = QComboBox(tb)
        for key in ("stain", "end_label", "southern_blot"):
            self.detect_cb.addItem(DETECTION_METHOD_LABELS[key], key)
        self.detect_cb.currentIndexChanged.connect(self._on_detection_changed)
        tb.addWidget(self.detect_cb)

        self.dark_gel_chk = QCheckBox("Dark UV", tb)
        self.dark_gel_chk.setChecked(True)
        self.dark_gel_chk.toggled.connect(self._on_controls_changed)
        tb.addWidget(self.dark_gel_chk)

        self.labels_chk = QCheckBox("Labels", tb)
        self.labels_chk.setChecked(True)
        self.labels_chk.toggled.connect(self._on_controls_changed)
        tb.addWidget(self.labels_chk)

        tb.addSeparator()
        exp_svg_act = QAction(
            get_qicon("file.export", theme_name=self.preferences.ui_theme),
            "Export Gel SVG...",
            self,
        )
        exp_svg_act.triggered.connect(self.export_gel_svg)
        self._icon_actions.append(("file.export", exp_svg_act))
        tb.addAction(exp_svg_act)

        exp_csv_act = QAction(
            get_qicon("file.save", theme_name=self.preferences.ui_theme),
            "Export Table CSV...",
            self,
        )
        exp_csv_act.triggered.connect(self.export_table_csv)
        self._icon_actions.append(("file.save", exp_csv_act))
        tb.addAction(exp_csv_act)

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

    def _on_detection_changed(self) -> None:
        det = self.detect_cb.currentData() or "stain"
        self.probe_bar.setVisible(det == "southern_blot")
        self.recompute_digest()

    def _on_controls_changed(self) -> None:
        self.recompute_digest()

    def open_sequence_selector(self) -> None:
        dlg = _QtSequenceMultiSelectDialog(
            self.records, set(self.selected_seq_indices), parent=self
        )
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self.selected_seq_indices = dlg.selected_indices
            self.recompute_digest()

    def open_enzyme_selector(self) -> None:
        if not self.records:
            return
        ref_idx = self.selected_seq_indices[0] if self.selected_seq_indices else 0
        dlg = QtEnzymeSelectorDialog(
            self.records[ref_idx],
            initial_selected=self.selected_enzymes,
            deduplicate_isoschizomers=self._deduplicate_isoschizomers,
            parent=self,
        )
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self._deduplicate_isoschizomers = dlg.deduplicate_isoschizomers
            self.selected_enzymes = dlg.selected_enzymes
            self.recompute_digest()

    def open_ladder_manager(self) -> None:
        dlg = QtCustomLadderDialog(parent=self)
        dlg.exec()
        self._populate_ladder_combo()
        self.recompute_digest()

    def recompute_digest(self) -> None:
        self.seq_btn.setText(f"Sequences ({len(self.selected_seq_indices)})...")
        enz_sorted = sorted(self.selected_enzymes, key=lambda s: s.lower())
        if len(enz_sorted) <= 2 and enz_sorted:
            self.enz_btn.setText(f"Enzymes: {', '.join(enz_sorted)}")
        else:
            self.enz_btn.setText(f"Enzymes ({len(enz_sorted)})...")

        det = self.detect_cb.currentData() or "stain"
        self.gel_config = GelSimulationConfig(
            concentration_pct=float(self.conc_sb.value()),
            matrix_type="agarose_dna",
            detection_method=det,  # type: ignore[arg-type]
            dark_uv_style=bool(self.dark_gel_chk.isChecked()),
            show_band_labels=bool(self.labels_chk.isChecked()),
            ladder_name=self.ladder_cb.currentText() or "NEB 1 kb Plus",
        )

        self.digest_results = []
        for idx in self.selected_seq_indices:
            rec = self.records[idx]
            scan = scan_restriction_enzymes(
                rec, deduplicate_isoschizomers=self._deduplicate_isoschizomers
            )
            self.digest_results.append(
                digest_sequence_with_fragments(rec, self.selected_enzymes, scan=scan)
            )

        sample_lanes, skipped_uncut = build_digest_gel_lanes(
            self.digest_results,
            detection_method=det,
            probe_seq=self.probe_ed.text().strip(),
        )
        self._skipped_uncut_circular = skipped_uncut

        if skipped_uncut:
            names_str = ", ".join(skipped_uncut)
            self.uncut_notice_lbl.setText(
                f"Uncut circular DNA ({names_str}) is not shown on the gel, because its migration "
                "cannot be predicted and will vary with supercoiling."
            )
            self.uncut_notice_lbl.setVisible(True)
        else:
            self.uncut_notice_lbl.setVisible(False)

        ladder = self._ladders.get(self.gel_config.ladder_name) or next(iter(self._ladders.values()))
        all_lanes = [build_ladder_lane(ladder)] + sample_lanes
        self.gel_canvas.set_data(all_lanes, self.gel_config)

        # Populate fragment table (include all digested sequences; note uncut circular rows)
        band_lookup: dict[tuple[str, int], tuple[int, int, float]] = {}
        for l_idx, lane in enumerate(all_lanes):
            if lane.is_ladder:
                continue
            for b_idx, band in enumerate(lane.bands):
                rn = str(band.meta.get("record_name", ""))
                fi = int(band.meta.get("frag_index", -1))
                band_lookup[(rn, fi)] = (l_idx, b_idx, band.intensity)

        rows: list[tuple[str, str, str, str, str, str, tuple[int, int] | None]] = []
        for dres in self.digest_results:
            if dres.is_uncut_circular:
                rows.append(
                    (
                        dres.record_name,
                        "—",
                        str(dres.seq_length),
                        f"1..{dres.seq_length}",
                        "Uncut (circular — omitted from gel)",
                        "—",
                        None,
                    )
                )
                continue
            for f_i, frag in enumerate(dres.fragments):
                info = band_lookup.get((dres.record_name, f_i))
                ends_s = f"{frag.left_enzyme} / {frag.right_enzyme}"
                if info is not None:
                    l_idx, b_idx, inten = info
                    res_st = band_resolution_status(
                        frag.length_bp,
                        concentration_pct=self.gel_config.concentration_pct,
                        matrix_type=self.gel_config.matrix_type,
                    )
                    if res_st == "run_off":
                        inten_s = f"{inten * 100.0:.1f}% (ran off gel)"
                        key = None
                    elif res_st == "reptation":
                        inten_s = f"{inten * 100.0:.1f}% (reptation zone)"
                        key = (l_idx, b_idx)
                    else:
                        inten_s = f"{inten * 100.0:.1f}%"
                        key = (l_idx, b_idx)
                else:
                    inten_s = "0.0% (no probe hit)" if det == "southern_blot" else "—"
                    key = None
                rows.append(
                    (
                        dres.record_name,
                        str(f_i + 1),
                        str(frag.length_bp),
                        f"{frag.start_bp}..{frag.end_bp}",
                        ends_s,
                        inten_s,
                        key,
                    )
                )

        self._table_row_band_key = [r[6] for r in rows]
        self.frag_table.setRowCount(len(rows))
        for r_i, row_vals in enumerate(rows):
            for c_i in range(6):
                self.frag_table.setItem(r_i, c_i, QTableWidgetItem(row_vals[c_i]))
        self.frag_table.resizeColumnsToContents()
        self.frag_hdr_lbl.setText(f"Digest Fragments ({len(rows)} row(s))")
        self.statusBar().showMessage(
            f"Digested {len(self.digest_results)} sequence(s) with {len(self.selected_enzymes)} enzyme(s)"
        )

    def _on_gel_band_selected(self, lane_idx: int, band_idx: int) -> None:
        if 0 <= lane_idx < len(self.gel_canvas.lanes):
            lane = self.gel_canvas.lanes[lane_idx]
            if 0 <= band_idx < len(lane.bands):
                self.detail_lbl.setText(lane.bands[band_idx].tooltip or lane.bands[band_idx].label)
        for r_i, key in enumerate(self._table_row_band_key):
            if key == (lane_idx, band_idx):
                self.frag_table.blockSignals(True)
                self.frag_table.selectRow(r_i)
                self.frag_table.blockSignals(False)
                break

    def _on_table_row_selected(self) -> None:
        rows = sorted({idx.row() for idx in self.frag_table.selectedIndexes()})
        if not rows:
            return
        r_i = rows[0]
        if 0 <= r_i < len(self._table_row_band_key):
            key = self._table_row_band_key[r_i]
            if key is not None:
                self.gel_canvas.set_selected_band(key[0], key[1])
                lane = self.gel_canvas.lanes[key[0]]
                self.detail_lbl.setText(lane.bands[key[1]].tooltip)
            else:
                self.gel_canvas.set_selected_band(None, None)

    def export_gel_svg(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Simulated Gel SVG", "restriction_digest_gel.svg", "SVG (*.svg)"
        )
        if not path:
            return
        try:
            enz_s = ", ".join(sorted(self.selected_enzymes)) or "Uncut"
            svg = render_gel_svg(
                self.gel_canvas.lanes,
                config=self.gel_config,
                title=f"Restriction Digest ({enz_s})",
            )
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(svg)
            self.statusBar().showMessage(f"Exported gel SVG to {path}")
        except Exception as exc:
            QMessageBox.critical(self, "SVG Export Error", str(exc))

    def export_table_csv(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Digest Fragments CSV", "restriction_digest_fragments.csv", "CSV (*.csv)"
        )
        if not path:
            return
        try:
            with open(path, "w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh)
                writer.writerow(["Sequence", "Fragment", "Size_bp", "Coordinates", "Ends", "Relative_Intensity"])
                for r in range(self.frag_table.rowCount()):
                    writer.writerow([
                        self.frag_table.item(r, c).text() if self.frag_table.item(r, c) else ""
                        for c in range(6)
                    ])
            self.statusBar().showMessage(f"Exported digest table to {path}")
        except Exception as exc:
            QMessageBox.critical(self, "CSV Export Error", str(exc))
