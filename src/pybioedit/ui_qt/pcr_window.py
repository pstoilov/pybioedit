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
        *,
        on_import_sets_from_annotations: Callable[[], None] | None = None,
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
        btn_add.setToolTip("Add a blank primer row (sets support 2 or more primers)")
        btn_add.clicked.connect(self._add_empty_row)
        btn_row.addWidget(btn_add)

        self.import_btn = QPushButton("Import", self)
        self.import_btn.setToolTip("Import primers from annotations, open windows, or clipboard text")
        imp_menu = QMenu(self.import_btn)
        if on_import_sets_from_annotations is not None:
            act_sets = imp_menu.addAction("Primer Sets from Annotations (group Primer3 sets)")
            act_sets.triggered.connect(on_import_sets_from_annotations)
        act_ann = imp_menu.addAction("Primers from Annotations (into current set)")
        act_ann.triggered.connect(self.import_from_annotations)
        act_win = imp_menu.addAction("From Open Windows...")
        act_win.triggered.connect(self.import_from_open_windows)
        act_paste = imp_menu.addAction("Paste FASTA / TSV / CSV...")
        act_paste.triggered.connect(self.import_from_paste)
        self.import_btn.setMenu(imp_menu)
        btn_row.addWidget(self.import_btn)

        btn_rc = QPushButton("RevComp", self)
        btn_rc.setToolTip("Reverse-complement selected primer sequence(s)")
        btn_rc.clicked.connect(self._revcomp_selected_rows)
        btn_row.addWidget(btn_rc)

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

    def _revcomp_selected_rows(self) -> None:
        rows = sorted({idx.row() for idx in self.table.selectedIndexes()})
        if not rows:
            return
        changed = False
        self._updating = True
        for r in rows:
            seq_it = self.table.item(r, 1)
            if seq_it is not None:
                cleaned = clean_dna_sequence(seq_it.text())
                if cleaned:
                    seq_it.setText(reverse_complement(cleaned))
                    changed = True
        self._updating = False
        if changed:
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


class _QtPrimerSetManagerWidget(QWidget):
    """Compact reusable manager for 1 or more named PrimerSets, each holding 2+ primers."""

    sets_changed = Signal()

    def __init__(
        self,
        get_annotation_sources: Callable[[], Sequence[SequenceRecord]],
        get_open_window_records: Callable[[], Sequence[SequenceRecord]],
        *,
        default_prefix: str = "Set",
        parent=None,
    ):
        super().__init__(parent)
        self._get_annotation_sources = get_annotation_sources
        self._default_prefix = default_prefix
        self.sets: list[tuple[str, list[Primer]]] = [(f"{default_prefix} 1", [])]
        self._active_idx: int = 0
        self._syncing: bool = False

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)

        top = QHBoxLayout()
        top.setSpacing(4)
        top.addWidget(QLabel("Set:", self))
        self.set_combo = QComboBox(self)
        self.set_combo.setToolTip(
            "Select active primer set (each set runs as a separate lane; supports 2 or more primers)"
        )
        self.set_combo.currentIndexChanged.connect(self._on_set_selected)
        top.addWidget(self.set_combo, stretch=1)

        b_add = QPushButton("+", self)
        b_add.setMaximumWidth(28)
        b_add.setToolTip("Add a new primer set (separate reaction / gel lane)")
        b_add.clicked.connect(self._add_set)
        top.addWidget(b_add)

        b_ren = QPushButton("Rename", self)
        b_ren.setToolTip("Rename the active primer set")
        b_ren.clicked.connect(self._rename_set)
        top.addWidget(b_ren)

        b_rm = QPushButton("-", self)
        b_rm.setMaximumWidth(28)
        b_rm.setToolTip("Remove the active primer set")
        b_rm.clicked.connect(self._remove_set)
        top.addWidget(b_rm)
        lay.addLayout(top)

        self.editor = _QtPrimerTableWidget(
            get_annotation_sources=get_annotation_sources,
            get_open_window_records=get_open_window_records,
            on_import_sets_from_annotations=self.import_sets_from_annotations,
            parent=self,
        )
        self.editor.primers_changed.connect(self.save_active_from_editor)
        lay.addWidget(self.editor, stretch=1)

        self.refresh_list()

    def refresh_list(self) -> None:
        if not self.sets:
            self.sets = [(f"{self._default_prefix} 1", [])]
        self.set_combo.blockSignals(True)
        self.set_combo.clear()
        for name, plist in self.sets:
            self.set_combo.addItem(f"{name} ({len(plist)} primers)")
        self._active_idx = max(0, min(len(self.sets) - 1, self._active_idx))
        self.set_combo.setCurrentIndex(self._active_idx)
        self.set_combo.blockSignals(False)
        self.load_active_into_editor()

    def _on_set_selected(self, row: int) -> None:
        if 0 <= row < len(self.sets):
            self._active_idx = row
            self.load_active_into_editor()

    def load_active_into_editor(self) -> None:
        if not (0 <= self._active_idx < len(self.sets)):
            return
        self._syncing = True
        _, plist = self.sets[self._active_idx]
        self.editor.set_primers(plist)
        self._syncing = False

    def save_active_from_editor(self) -> None:
        if self._syncing or not (0 <= self._active_idx < len(self.sets)):
            return
        name, _ = self.sets[self._active_idx]
        plist = self.editor.primers()
        self.sets[self._active_idx] = (name, plist)
        if 0 <= self._active_idx < self.set_combo.count():
            self.set_combo.setItemText(self._active_idx, f"{name} ({len(plist)} primers)")
        self.sets_changed.emit()

    def set_primer_sets(
        self,
        new_sets: Sequence[PrimerSet] | Sequence[tuple[str, Sequence[Primer]]],
    ) -> None:
        converted: list[tuple[str, list[Primer]]] = []
        for item in new_sets:
            if isinstance(item, PrimerSet):
                converted.append((item.name, list(item.primers)))
            else:
                name, plist = item
                converted.append((str(name), list(plist)))
        self.sets = converted or [(f"{self._default_prefix} 1", [])]
        self._active_idx = 0
        self.refresh_list()
        self.sets_changed.emit()

    def primer_sets(self) -> list[PrimerSet]:
        return [PrimerSet(name, tuple(plist)) for name, plist in self.sets if plist]

    def _add_set(self) -> None:
        default_name = f"{self._default_prefix} {len(self.sets) + 1}"
        name, ok = QInputDialog.getText(
            self, "Add Primer Set", "Primer set name:", text=default_name
        )
        if not ok or not name.strip():
            return
        self.sets.append((name.strip(), []))
        self._active_idx = len(self.sets) - 1
        self.refresh_list()
        self.sets_changed.emit()

    def _rename_set(self) -> None:
        if not (0 <= self._active_idx < len(self.sets)):
            return
        cur_name, plist = self.sets[self._active_idx]
        name, ok = QInputDialog.getText(self, "Rename Primer Set", "New name:", text=cur_name)
        if ok and name.strip():
            self.sets[self._active_idx] = (name.strip(), plist)
            self.refresh_list()
            self.sets_changed.emit()

    def _remove_set(self) -> None:
        if len(self.sets) <= 1:
            QMessageBox.information(self, "Cannot Remove", "At least one primer set is required.")
            return
        if 0 <= self._active_idx < len(self.sets):
            self.sets.pop(self._active_idx)
            self._active_idx = max(0, self._active_idx - 1)
            self.refresh_list()
            self.sets_changed.emit()

    def import_sets_from_annotations(self) -> None:
        sources = list(self._get_annotation_sources())
        found_sets: list[PrimerSet] = []
        for rec in sources:
            found_sets.extend(
                extract_primer_sets_from_annotations(
                    rec, default_set_name=f"{self._default_prefix} 1"
                )
            )
        if not found_sets:
            QMessageBox.information(
                self,
                "No Primer Annotations",
                "No features with category 'Primer' or 'Primer site' were found on the selected template(s).",
            )
            return
        # Replace default empty placeholder set if nothing was defined yet
        if len(self.sets) == 1 and not self.sets[0][1]:
            self.set_primer_sets(found_sets)
            return
        existing_names = {n for n, _ in self.sets}
        for ps in found_sets:
            nm = ps.name
            idx = 2
            while nm in existing_names:
                nm = f"{ps.name} ({idx})"
                idx += 1
            existing_names.add(nm)
            self.sets.append((nm, list(ps.primers)))
        self._active_idx = len(self.sets) - 1
        self.refresh_list()
        self.sets_changed.emit()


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
