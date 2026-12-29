"""Reusable PySide6 dialogs and primer-list widgets extracted from Virtual PCR window."""

from __future__ import annotations

from typing import Callable, Sequence

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..io.alignment_io import parse_sequences
from ..models import (
    GenotypingSample,
    Primer,
    PrimerSet,
    SequenceRecord,
    clean_dna_sequence,
    extract_primer_sets_from_annotations,
    extract_primers_from_annotations,
    primer_from_record,
    reverse_complement,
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
