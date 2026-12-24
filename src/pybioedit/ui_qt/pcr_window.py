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
from PySide6.QtGui import QAction, QGuiApplication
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
    extract_primers_from_annotations,
    extract_spliced_isoforms,
    get_all_ladders,
    primer_from_record,
    simulate_genotyping_pcr,
    simulate_nested_pcr,
    simulate_overlap_pcr,
    simulate_pcr_reaction,
    simulate_spliced_pcr,
)
from .gel_canvas import QtCustomLadderDialog, QtGelCanvas
from .icons import get_qicon

PCR_WORKFLOW_MODES: tuple[tuple[str, str], ...] = (
    ("simple", "Simple PCR"),
    ("nested", "Nested PCR"),
    ("genotyping", "Genotyping (Multi-Sample)"),
    ("overlap", "Overlap Extension (SOE) PCR"),
    ("spliced", "Spliced / Exon & cDNA PCR"),
)


def parse_primers_text(raw_text: str) -> list[Primer]:
    """Parse bulk primer text in FASTA, TSV/CSV (`name, seq[, tail]`), or one-per-line format."""
    text = str(raw_text or "").strip()
    if not text:
        return []

    primers: list[Primer] = []
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if not lines:
        return []

    # FASTA mode if any header line starts with '>'
    if any(ln.startswith(">") for ln in lines):
        cur_name = ""
        cur_seq: list[str] = []
        idx = 1
        for ln in lines:
            if ln.startswith(">"):
                if cur_seq:
                    seq_clean = clean_dna_sequence("".join(cur_seq))
                    if seq_clean:
                        primers.append(Primer(cur_name or f"Primer_{idx}", seq_clean))
                        idx += 1
                cur_name = ln[1:].strip().split()[0] if ln[1:].strip() else f"Primer_{idx}"
                cur_seq = []
            else:
                cur_seq.append(ln)
        if cur_seq:
            seq_clean = clean_dna_sequence("".join(cur_seq))
            if seq_clean:
                primers.append(Primer(cur_name or f"Primer_{idx}", seq_clean))
        return primers

    # Delimited or raw one-per-line format
    auto_idx = 1
    for ln in lines:
        if ln.startswith("#"):
            continue
        if "\t" in ln:
            parts = [p.strip() for p in ln.split("\t") if p.strip()]
        elif "," in ln:
            parts = [p.strip() for p in ln.split(",") if p.strip()]
        else:
            parts = ln.split()

        if len(parts) >= 2:
            name = parts[0]
            seq_clean = clean_dna_sequence(parts[1])
            tail_clean = clean_dna_sequence(parts[2]) if len(parts) >= 3 else ""
            if seq_clean:
                primers.append(Primer(name, seq_clean, tail_5prime=tail_clean))
                auto_idx += 1
        elif len(parts) == 1:
            seq_clean = clean_dna_sequence(parts[0])
            if seq_clean:
                primers.append(Primer(f"Primer_{auto_idx}", seq_clean))
                auto_idx += 1

    return primers


class _QtPasteFastaDialog(QDialog):
    """Dialog to paste one or more FASTA or raw DNA sequences."""

    def __init__(self, title: str = "Paste FASTA Sequence(s)", parent=None):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(520, 320)
        self.records: list[SequenceRecord] = []

        lay = QVBoxLayout(self)
        lay.addWidget(QLabel("Paste FASTA entries (`>Name`) or a raw DNA sequence:", self))
        self.text_edit = QPlainTextEdit(self)
        self.text_edit.setPlaceholderText(">Template_1\nATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAG...")
        lay.addWidget(self.text_edit, stretch=1)

        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
            self,
        )
        btns.accepted.connect(self._on_accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    def _on_accept(self) -> None:
        raw = self.text_edit.toPlainText().strip()
        if not raw:
            QMessageBox.warning(self, "Empty Input", "Please paste at least one sequence.")
            return
        if not raw.startswith(">"):
            raw = f">Pasted_Seq\n{raw}"
        try:
            recs = parse_sequences(raw)
        except Exception as exc:
            QMessageBox.warning(self, "Parse Error", f"Could not parse FASTA text:\n{exc}")
            return
        if not recs:
            QMessageBox.warning(self, "No Sequences", "No valid sequences were found.")
            return
        self.records = recs
        self.accept()


class _QtPastePrimersDialog(QDialog):
    """Dialog for bulk-pasting primers in FASTA, TSV/CSV, or plain line format."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Paste Primers (FASTA / TSV / CSV)")
        self.resize(500, 300)
        self.primers: list[Primer] = []

        lay = QVBoxLayout(self)
        lay.addWidget(
            QLabel(
                "Paste primers in FASTA (>F1 + sequence), TSV/CSV (F1, ATGC...[, 5'tail]), "
                "or one sequence per line:",
                self,
            )
        )
        self.text_edit = QPlainTextEdit(self)
        self.text_edit.setPlaceholderText("F1\tATGCTAGCTGATCGATGCTA\nR1\tGATCCACTGGAACCTTCAGG")
        lay.addWidget(self.text_edit, stretch=1)

        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
            self,
        )
        btns.accepted.connect(self._on_accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    def _on_accept(self) -> None:
        parsed = parse_primers_text(self.text_edit.toPlainText())
        if not parsed:
            QMessageBox.warning(self, "No Primers", "No valid DNA primer sequences were found.")
            return
        self.primers = parsed
        self.accept()


class _QtSelectRecordsDialog(QDialog):
    """Multi-select dialog for picking SequenceRecords from open PyBioEdit windows."""

    def __init__(
        self,
        records: Sequence[SequenceRecord],
        title: str = "Select Sequences from Open Windows",
        prompt: str = "Check one or more sequences to import:",
        parent=None,
    ):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(440, 340)
        self._records = list(records)
        self.selected_records: list[SequenceRecord] = []

        lay = QVBoxLayout(self)
        lay.addWidget(QLabel(prompt, self))

        self.list_widget = QListWidget(self)
        for idx, rec in enumerate(self._records):
            item = QListWidgetItem(f"{rec.name} ({rec.ungapped_length} bp, {rec.topology})")
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(Qt.CheckState.Unchecked)
            item.setData(Qt.ItemDataRole.UserRole, idx)
            self.list_widget.addItem(item)
        lay.addWidget(self.list_widget, stretch=1)

        sel_row = QHBoxLayout()
        btn_all = QPushButton("Select All", self)
        btn_all.clicked.connect(lambda: self._set_all(Qt.CheckState.Checked))
        btn_none = QPushButton("Select None", self)
        btn_none.clicked.connect(lambda: self._set_all(Qt.CheckState.Unchecked))
        sel_row.addWidget(btn_all)
        sel_row.addWidget(btn_none)
        sel_row.addStretch(1)
        lay.addLayout(sel_row)

        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
            self,
        )
        btns.accepted.connect(self._on_accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    def _set_all(self, state: Qt.CheckState) -> None:
        for i in range(self.list_widget.count()):
            self.list_widget.item(i).setCheckState(state)

    def _on_accept(self) -> None:
        chosen: list[SequenceRecord] = []
        for i in range(self.list_widget.count()):
            it = self.list_widget.item(i)
            if it.checkState() == Qt.CheckState.Checked:
                idx = int(it.data(Qt.ItemDataRole.UserRole))
                chosen.append(self._records[idx])
        self.selected_records = chosen
        self.accept()


class _QtEditSampleDialog(QDialog):
    """Dialog to add or edit a GenotypingSample (name + zero or more allele templates)."""

    def __init__(
        self,
        available_template_names: Sequence[str],
        initial_sample: GenotypingSample | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.setWindowTitle("Edit Genotyping Sample" if initial_sample else "Add Genotyping Sample")
        self.resize(380, 300)
        self.sample: GenotypingSample | None = None

        lay = QVBoxLayout(self)
        form = QFormLayout()
        self.name_edit = QLineEdit(initial_sample.name if initial_sample else "", self)
        self.name_edit.setPlaceholderText("e.g., WT/Flox or NTC (H2O)")
        form.addRow("Sample Name:", self.name_edit)
        lay.addLayout(form)

        lay.addWidget(QLabel("Templates present in this sample (leave all unchecked for NTC):", self))
        self.tpl_list = QListWidget(self)
        selected_set = set(initial_sample.template_names) if initial_sample else set()
        for tname in available_template_names:
            it = QListWidgetItem(tname)
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(Qt.CheckState.Checked if tname in selected_set else Qt.CheckState.Unchecked)
            self.tpl_list.addItem(it)
        lay.addWidget(self.tpl_list, stretch=1)

        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
            self,
        )
        btns.accepted.connect(self._on_accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    def _on_accept(self) -> None:
        chosen = [
            self.tpl_list.item(i).text()
            for i in range(self.tpl_list.count())
            if self.tpl_list.item(i).checkState() == Qt.CheckState.Checked
        ]
        name = self.name_edit.text().strip()
        if not name:
            name = "/".join(chosen) if chosen else "NTC (H2O)"
        self.sample = GenotypingSample(name=name, template_names=tuple(chosen))
        self.accept()


class _QtPrimerTableWidget(QWidget):
    """Reusable editable primer list supporting annotations, open-window records, and bulk paste."""

    primers_changed = Signal()

    def __init__(
        self,
        get_annotation_sources: Callable[[], Sequence[SequenceRecord]],
        get_open_window_records: Callable[[], Sequence[SequenceRecord]],
        parent=None,
    ):
        super().__init__(parent)
        self._get_annotation_sources = get_annotation_sources
        self._get_open_window_records = get_open_window_records
        self._updating = False

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)

        btn_row = QHBoxLayout()
        btn_row.setSpacing(4)

        btn_add = QPushButton("+ Row", self)
        btn_add.setToolTip("Add a blank primer row")
        btn_add.clicked.connect(self._add_empty_row)
        btn_row.addWidget(btn_add)

        btn_ann = QPushButton("From Annotations", self)
        btn_ann.setToolTip("Import annotated Primer features (including 5' tails) from selected template(s)")
        btn_ann.clicked.connect(self.import_from_annotations)
        btn_row.addWidget(btn_ann)

        btn_win = QPushButton("From Windows...", self)
        btn_win.setToolTip("Select primer sequences from open PyBioEdit windows")
        btn_win.clicked.connect(self.import_from_open_windows)
        btn_row.addWidget(btn_win)

        btn_paste = QPushButton("Paste...", self)
        btn_paste.setToolTip("Bulk paste primers in FASTA, TSV/CSV, or plain line format")
        btn_paste.clicked.connect(self.import_from_paste)
        btn_row.addWidget(btn_paste)

        btn_del = QPushButton("Remove", self)
        btn_del.clicked.connect(self._remove_selected_rows)
        btn_row.addWidget(btn_del)

        btn_row.addStretch(1)
        lay.addLayout(btn_row)

        self.table = QTableWidget(0, 3, self)
        self.table.setHorizontalHeaderLabels(["Name", "Sequence (5'->3')", "5' Tail"])
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        hdr = self.table.horizontalHeader()
        hdr.setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        hdr.setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        hdr.setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        self.table.itemChanged.connect(self._on_item_changed)
        lay.addWidget(self.table, stretch=1)

    def _on_item_changed(self, _item: QTableWidgetItem) -> None:
        if not self._updating:
            self.primers_changed.emit()

    def _add_empty_row(self) -> None:
        self._updating = True
        r = self.table.rowCount()
        self.table.insertRow(r)
        self.table.setItem(r, 0, QTableWidgetItem(f"Primer_{r + 1}"))
        self.table.setItem(r, 1, QTableWidgetItem(""))
        self.table.setItem(r, 2, QTableWidgetItem(""))
        self._updating = False
        self.table.setCurrentCell(r, 1)
        self.primers_changed.emit()

    def _remove_selected_rows(self) -> None:
        rows = sorted({idx.row() for idx in self.table.selectedIndexes()}, reverse=True)
        if not rows:
            return
        self._updating = True
        for r in rows:
            self.table.removeRow(r)
        self._updating = False
        self.primers_changed.emit()

    def set_primers(self, primers: Sequence[Primer]) -> None:
        self._updating = True
        self.table.setRowCount(0)
        for p in primers:
            r = self.table.rowCount()
            self.table.insertRow(r)
            self.table.setItem(r, 0, QTableWidgetItem(p.name))
            self.table.setItem(r, 1, QTableWidgetItem(p.sequence))
            self.table.setItem(r, 2, QTableWidgetItem(p.tail_5prime))
        self._updating = False
        self.primers_changed.emit()

    def append_primers(self, primers: Sequence[Primer]) -> int:
        existing_sigs = {(p.name, p.sequence, p.tail_5prime) for p in self.primers()}
        added = 0
        self._updating = True
        for p in primers:
            sig = (p.name, p.sequence, p.tail_5prime)
            if not p.sequence or sig in existing_sigs:
                continue
            existing_sigs.add(sig)
            r = self.table.rowCount()
            self.table.insertRow(r)
            self.table.setItem(r, 0, QTableWidgetItem(p.name))
            self.table.setItem(r, 1, QTableWidgetItem(p.sequence))
            self.table.setItem(r, 2, QTableWidgetItem(p.tail_5prime))
            added += 1
        self._updating = False
        if added > 0:
            self.primers_changed.emit()
        return added

    def primers(self) -> list[Primer]:
        out: list[Primer] = []
        for r in range(self.table.rowCount()):
            name_it = self.table.item(r, 0)
            seq_it = self.table.item(r, 1)
            tail_it = self.table.item(r, 2)
            seq_clean = clean_dna_sequence(seq_it.text() if seq_it else "")
            if not seq_clean:
                continue
            name = (name_it.text().strip() if name_it else "") or f"Primer_{r + 1}"
            tail = clean_dna_sequence(tail_it.text() if tail_it else "")
            out.append(Primer(name=name, sequence=seq_clean, tail_5prime=tail))
        return out

    def import_from_annotations(self) -> None:
        sources = list(self._get_annotation_sources())
        found: list[Primer] = []
        for rec in sources:
            found.extend(extract_primers_from_annotations(rec))
        if not found:
            QMessageBox.information(
                self,
                "No Primer Annotations",
                "No features with category 'Primer' or 'Primer site' were found on the selected template(s).",
            )
            return
        self.append_primers(found)

    def import_from_open_windows(self) -> None:
        pool = list(self._get_open_window_records())
        if not pool:
            QMessageBox.information(
                self,
                "No Open Sequences",
                "No sequences are available in open PyBioEdit windows.",
            )
            return
        dlg = _QtSelectRecordsDialog(
            pool,
            title="Select Primers from Open Windows",
            prompt="Check sequence records to add as 5'->3' primers:",
            parent=self,
        )
        if dlg.exec() == QDialog.DialogCode.Accepted and dlg.selected_records:
            self.append_primers([primer_from_record(r) for r in dlg.selected_records])

    def import_from_paste(self) -> None:
        dlg = _QtPastePrimersDialog(parent=self)
        if dlg.exec() == QDialog.DialogCode.Accepted and dlg.primers:
            self.append_primers(dlg.primers)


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

        # Genotyping three-list state (D3)
        self._geno_samples: list[GenotypingSample] = []
        self._geno_primer_sets: list[tuple[str, list[Primer]]] = [("Assay 1", [])]
        self._geno_active_pset_idx: int = 0
        self._syncing_geno_pset: bool = False

        self._build_toolbar()
        self._build_ui()
        self._populate_template_widgets()

        # Pre-seed Simple mode primers from initial template annotations if available
        if self.template_pool:
            init_rec = self.template_pool[self._initial_idx]
            ann_primers = extract_primers_from_annotations(init_rec)
            if ann_primers:
                self.simple_primers.set_primers(ann_primers)
                self.spliced_primers.set_primers(ann_primers)
                self._geno_primer_sets[0] = ("Assay 1", list(ann_primers))
                self._load_active_geno_pset_into_editor()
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

        # ---- Left panel: Mode-specific stack + shared binding params ----
        left_widget = QWidget(main_split)
        left_widget.setMinimumWidth(400)
        left_lay = QVBoxLayout(left_widget)
        left_lay.setContentsMargins(0, 0, 4, 0)
        left_lay.setSpacing(6)

        self.mode_stack = QStackedWidget(left_widget)
        self.mode_stack.addWidget(self._build_simple_page())
        self.mode_stack.addWidget(self._build_nested_page())
        self.mode_stack.addWidget(self._build_genotyping_page())
        self.mode_stack.addWidget(self._build_overlap_page())
        self.mode_stack.addWidget(self._build_spliced_page())
        left_lay.addWidget(self.mode_stack, stretch=1)

        # Shared binding & resolution parameters
        params_box = QGroupBox("Binding & Gel Parameters", left_widget)
        pgrid = QGridLayout(params_box)
        pgrid.setContentsMargins(8, 6, 8, 6)
        pgrid.setHorizontalSpacing(8)
        pgrid.setVerticalSpacing(4)

        pgrid.addWidget(QLabel("Min 3' match:", params_box), 0, 0)
        self.min_3prime_sb = QSpinBox(params_box)
        self.min_3prime_sb.setRange(6, 30)
        self.min_3prime_sb.setValue(12)
        self.min_3prime_sb.setSuffix(" bp")
        pgrid.addWidget(self.min_3prime_sb, 0, 1)

        pgrid.addWidget(QLabel("Max mismatches:", params_box), 0, 2)
        self.max_mm_sb = QSpinBox(params_box)
        self.max_mm_sb.setRange(0, 6)
        self.max_mm_sb.setValue(2)
        pgrid.addWidget(self.max_mm_sb, 0, 3)

        pgrid.addWidget(QLabel("Max product:", params_box), 1, 0)
        self.max_amp_sb = QSpinBox(params_box)
        self.max_amp_sb.setRange(100, 50000)
        self.max_amp_sb.setSingleStep(500)
        self.max_amp_sb.setValue(15000)
        self.max_amp_sb.setSuffix(" bp")
        pgrid.addWidget(self.max_amp_sb, 1, 1)

        pgrid.addWidget(QLabel("Co-migration tol:", params_box), 1, 2)
        self.comig_tol_sb = QDoubleSpinBox(params_box)
        self.comig_tol_sb.setRange(0.0, 20.0)
        self.comig_tol_sb.setSingleStep(0.5)
        self.comig_tol_sb.setDecimals(1)
        self.comig_tol_sb.setValue(5.0)
        self.comig_tol_sb.setSuffix("%")
        pgrid.addWidget(self.comig_tol_sb, 1, 3)

        left_lay.addWidget(params_box)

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
        main_split.setSizes([460, 760])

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
        tlay.addLayout(self._make_template_io_row(tpl_box))
        lay.addWidget(tpl_box)

        pbox = QGroupBox("Primers", page)
        play = QVBoxLayout(pbox)
        self.simple_primers = _QtPrimerTableWidget(
            get_annotation_sources=self._simple_annotation_sources,
            get_open_window_records=self._all_open_records,
            parent=pbox,
        )
        play.addWidget(self.simple_primers)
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

        # Tab 3: Primer Sets (one gel group per Primer Set x Sample)
        t3 = QWidget(self.geno_tabs)
        t3_lay = QVBoxLayout(t3)

        pset_top = QHBoxLayout()
        self.geno_pset_list = QListWidget(t3)
        self.geno_pset_list.setMaximumHeight(95)
        self.geno_pset_list.currentRowChanged.connect(self._on_geno_pset_selected)
        pset_top.addWidget(self.geno_pset_list, stretch=1)

        pset_btns = QVBoxLayout()
        b_add_ps = QPushButton("+ Add Set", t3)
        b_add_ps.clicked.connect(self._geno_add_primer_set)
        b_ren_ps = QPushButton("Rename...", t3)
        b_ren_ps.clicked.connect(self._geno_rename_primer_set)
        b_rm_ps = QPushButton("Remove", t3)
        b_rm_ps.clicked.connect(self._geno_remove_primer_set)
        pset_btns.addWidget(b_add_ps)
        pset_btns.addWidget(b_ren_ps)
        pset_btns.addWidget(b_rm_ps)
        pset_btns.addStretch(1)
        pset_top.addLayout(pset_btns)
        t3_lay.addLayout(pset_top)

        self.geno_pset_editor = _QtPrimerTableWidget(
            get_annotation_sources=self._geno_checked_templates,
            get_open_window_records=self._all_open_records,
            parent=t3,
        )
        self.geno_pset_editor.primers_changed.connect(self._save_active_geno_pset_from_editor)
        t3_lay.addWidget(self.geno_pset_editor, stretch=1)
        self.geno_tabs.addTab(t3, "3. Primer Sets")

        lay.addWidget(self.geno_tabs, stretch=1)
        self._refresh_geno_pset_list()
        return page

    def _build_overlap_page(self) -> QWidget:
        page = QWidget(self)
        lay = QVBoxLayout(page)
        lay.setContentsMargins(2, 2, 2, 2)

        tpl_box = QGroupBox("Overlapping Fragments (Ordered 5' -> 3')", page)
        tlay = QVBoxLayout(tpl_box)
        self.overlap_list = QListWidget(tpl_box)
        self.overlap_list.setMaximumHeight(125)
        tlay.addWidget(self.overlap_list)

        ov_btns = QHBoxLayout()
        b_add = QPushButton("+ Add from Pool...", tpl_box)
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
        self.open_fused_btn = QPushButton("Open Fused Intermediate", tpl_box)
        self.open_fused_btn.setEnabled(False)
        self.open_fused_btn.clicked.connect(self.open_fused_intermediate)
        ov_opt.addWidget(self.open_fused_btn)
        ov_opt.addStretch(1)
        tlay.addLayout(ov_opt)
        tlay.addLayout(self._make_template_io_row(tpl_box))
        lay.addWidget(tpl_box)

        pbox = QGroupBox("Flanking Primers", page)
        play = QVBoxLayout(pbox)
        self.overlap_primers = _QtPrimerTableWidget(
            get_annotation_sources=self._overlap_selected_templates,
            get_open_window_records=self._all_open_records,
            parent=pbox,
        )
        play.addWidget(self.overlap_primers)
        lay.addWidget(pbox, stretch=1)
        return page

    def _build_spliced_page(self) -> QWidget:
        page = QWidget(self)
        lay = QVBoxLayout(page)
        lay.setContentsMargins(2, 2, 2, 2)

        g_box = QGroupBox("Genomic DNA (Case A: Multi-Segment mRNA/CDS) & cDNA Collection", page)
        glay = QVBoxLayout(g_box)

        grow = QHBoxLayout()
        grow.addWidget(QLabel("Genomic DNA:", g_box))
        self.spliced_gdna_cb = QComboBox(g_box)
        self.spliced_gdna_cb.currentIndexChanged.connect(self._update_spliced_isoform_summary)
        grow.addWidget(self.spliced_gdna_cb, stretch=1)
        glay.addLayout(grow)

        self.spliced_iso_lbl = QLabel("No genomic DNA selected.", g_box)
        glay.addWidget(self.spliced_iso_lbl)

        glay.addWidget(QLabel("Additional / Direct cDNA Sequences (optional):", g_box))
        self.spliced_cdna_list = QListWidget(g_box)
        self.spliced_cdna_list.setMaximumHeight(95)
        glay.addWidget(self.spliced_cdna_list)
        glay.addLayout(self._make_template_io_row(g_box))
        lay.addWidget(g_box)

        pbox = QGroupBox("Exon-Spanning Primers", page)
        play = QVBoxLayout(pbox)
        self.spliced_primers = _QtPrimerTableWidget(
            get_annotation_sources=self._spliced_annotation_sources,
            get_open_window_records=self._all_open_records,
            parent=pbox,
        )
        play.addWidget(self.spliced_primers)
        lay.addWidget(pbox, stretch=1)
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

    def _refresh_geno_pset_list(self) -> None:
        self.geno_pset_list.blockSignals(True)
        self.geno_pset_list.clear()
        for name, plist in self._geno_primer_sets:
            self.geno_pset_list.addItem(f"{name} ({len(plist)} primers)")
        self._geno_active_pset_idx = max(0, min(len(self._geno_primer_sets) - 1, self._geno_active_pset_idx))
        if self._geno_primer_sets:
            self.geno_pset_list.setCurrentRow(self._geno_active_pset_idx)
        self.geno_pset_list.blockSignals(False)
        self._load_active_geno_pset_into_editor()

    def _on_geno_pset_selected(self, row: int) -> None:
        if 0 <= row < len(self._geno_primer_sets):
            self._geno_active_pset_idx = row
            self._load_active_geno_pset_into_editor()

    def _load_active_geno_pset_into_editor(self) -> None:
        if not (0 <= self._geno_active_pset_idx < len(self._geno_primer_sets)):
            return
        self._syncing_geno_pset = True
        _, plist = self._geno_primer_sets[self._geno_active_pset_idx]
        self.geno_pset_editor.set_primers(plist)
        self._syncing_geno_pset = False

    def _save_active_geno_pset_from_editor(self) -> None:
        if self._syncing_geno_pset or not (0 <= self._geno_active_pset_idx < len(self._geno_primer_sets)):
            return
        name, _ = self._geno_primer_sets[self._geno_active_pset_idx]
        plist = self.geno_pset_editor.primers()
        self._geno_primer_sets[self._geno_active_pset_idx] = (name, plist)
        it = self.geno_pset_list.item(self._geno_active_pset_idx)
        if it is not None:
            it.setText(f"{name} ({len(plist)} primers)")

    def _geno_add_primer_set(self) -> None:
        default_name = f"Assay {len(self._geno_primer_sets) + 1}"
        name, ok = QInputDialog.getText(self, "Add Primer Set", "Primer set / assay name:", text=default_name)
        if not ok or not name.strip():
            return
        self._geno_primer_sets.append((name.strip(), []))
        self._geno_active_pset_idx = len(self._geno_primer_sets) - 1
        self._refresh_geno_pset_list()

    def _geno_rename_primer_set(self) -> None:
        if not (0 <= self._geno_active_pset_idx < len(self._geno_primer_sets)):
            return
        cur_name, plist = self._geno_primer_sets[self._geno_active_pset_idx]
        name, ok = QInputDialog.getText(self, "Rename Primer Set", "New name:", text=cur_name)
        if ok and name.strip():
            self._geno_primer_sets[self._geno_active_pset_idx] = (name.strip(), plist)
            self._refresh_geno_pset_list()

    def _geno_remove_primer_set(self) -> None:
        if len(self._geno_primer_sets) <= 1:
            QMessageBox.information(self, "Cannot Remove", "At least one primer set is required.")
            return
        if 0 <= self._geno_active_pset_idx < len(self._geno_primer_sets):
            self._geno_primer_sets.pop(self._geno_active_pset_idx)
            self._geno_active_pset_idx = max(0, self._geno_active_pset_idx - 1)
            self._refresh_geno_pset_list()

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
            return
        isos = extract_spliced_isoforms(g)
        if isos:
            names = ", ".join(r.name for r in isos[:4])
            extra = f" (+{len(isos) - 4} more)" if len(isos) > 4 else ""
            self.spliced_iso_lbl.setText(f"Detected {len(isos)} transcript isoform(s): {names}{extra}")
        else:
            self.spliced_iso_lbl.setText("No multi-segment mRNA/transcript/CDS features detected on gDNA.")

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
            primers = self.simple_primers.primers()
            if srcs and primers:
                tpl = srcs[0]
                amps = simulate_pcr_reaction([tpl], PrimerSet("Simple", tuple(primers)), **opts)
                lane_specs.append((tpl.name, "", amps))
            else:
                status_note = "Select a template and add >=2 primers to run Simple PCR."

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
            psets = [
                PrimerSet(name, tuple(plist))
                for name, plist in self._geno_primer_sets
                if plist
            ]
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
            primers = self.spliced_primers.primers()
            if (g_rec is not None or cdna) and primers:
                res = simulate_spliced_pcr(
                    PrimerSet("Spliced", tuple(primers)),
                    genomic_record=g_rec,
                    cdna_records=cdna,
                    **opts,
                )
                for lane_name, amps in res.items():
                    lane_specs.append((lane_name, "", amps))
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

        n_sample_lanes = sum(1 for l in lanes if not l.is_ladder)
        n_amps = len(self._table_amplicons)
        parts = [f"{n_sample_lanes} lane(s)", f"{n_amps} amplicon(s)"]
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
