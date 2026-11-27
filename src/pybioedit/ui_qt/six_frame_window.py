"""PySide6 Sorted Six-Frame Translation Options & ORF Results Window."""

from __future__ import annotations

from typing import Callable

from PySide6.QtCore import Qt
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QComboBox,
    QDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..constants import ANNOTATION_COLOR_PALETTE
from ..models import SequenceAnnotation, SequenceRecord
from ..models.analysis import OrfResult, find_six_frame_orfs


class QtSixFrameOptionsDialog(QDialog):
    """Modal options dialog for Sorted Six-Frame Translation."""

    def __init__(self, record_name: str, parent=None):
        super().__init__(parent)
        self.setWindowTitle(f"Sorted Six-Frame Translation — {record_name}")
        self.resize(400, 200)
        self.result_options: tuple[str, str, int] | None = None

        root = QVBoxLayout(self)
        form = QFormLayout()

        self.mode_cb = QComboBox(self)
        self.mode_cb.addItems(["ATG", "Any", "Other"])
        self.mode_cb.currentTextChanged.connect(self._on_mode_changed)
        form.addRow("Initiation Codon:", self.mode_cb)

        self.custom_ed = QLineEdit("GTG", self)
        self.custom_ed.setMaxLength(3)
        self.custom_ed.setEnabled(False)
        form.addRow("Custom Start Codon (3 nt):", self.custom_ed)

        self.min_len_sb = QSpinBox(self)
        self.min_len_sb.setRange(3, 50000)
        self.min_len_sb.setSingleStep(30)
        self.min_len_sb.setValue(150)
        form.addRow("Minimum ORF Length (nt):", self.min_len_sb)

        root.addLayout(form)

        bar = QHBoxLayout()
        bar.addStretch(1)
        ok_btn = QPushButton("Find ORFs", self)
        ok_btn.setDefault(True)
        ok_btn.clicked.connect(self._on_ok)
        bar.addWidget(ok_btn)
        cancel_btn = QPushButton("Cancel", self)
        cancel_btn.clicked.connect(self.reject)
        bar.addWidget(cancel_btn)
        root.addLayout(bar)

    def _on_mode_changed(self, text: str) -> None:
        self.custom_ed.setEnabled(text == "Other")

    def _on_ok(self) -> None:
        mode = self.mode_cb.currentText()
        custom = self.custom_ed.text().strip().upper()
        if mode == "Other" and len(custom) != 3:
            QMessageBox.warning(self, "Invalid Codon", "Custom initiation codon must be exactly 3 nucleotides.")
            return
        self.result_options = (mode, custom, int(self.min_len_sb.value()))
        self.accept()


class QtSortedSixFrameWindow(QMainWindow):
    """Displays sorted candidate ORFs across all 6 reading frames with FASTA copy, open, and annotate actions."""

    def __init__(
        self,
        record: SequenceRecord,
        initiation_mode: str = "ATG",
        custom_start_codon: str = "",
        min_nt_length: int = 150,
        on_open_new_records: Callable[[list[SequenceRecord], str], None] | None = None,
        on_annotate_record: Callable[[list[SequenceAnnotation]], None] | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.record = record
        self._on_open_new_records = on_open_new_records
        self._on_annotate_record = on_annotate_record
        self.orfs: list[OrfResult] = find_six_frame_orfs(
            record.ungapped_sequence_str,
            initiation_mode=initiation_mode,
            custom_start_codon=custom_start_codon,
            min_nt_length=min_nt_length,
        )

        self.setWindowTitle(f"PyBioEdit (Qt) — Sorted Six-Frame Translation: {record.name}")
        self.resize(880, 560)

        central = QWidget(self)
        self.setCentralWidget(central)
        lay = QVBoxLayout(central)

        lay.addWidget(
            QLabel(
                f"Sequence: <b>{record.name}</b> ({len(record.ungapped_sequence_str)} nt) | "
                f"Mode: {initiation_mode} | Min nt: {min_nt_length} | Found: <b>{len(self.orfs)} ORF(s)</b>",
                central,
            )
        )

        splitter = QSplitter(Qt.Orientation.Vertical, central)
        lay.addWidget(splitter, stretch=1)

        self.table = QTableWidget(len(self.orfs), 7, splitter)
        self.table.setHorizontalHeaderLabels(
            ["Frame", "Strand", "Start (1-based)", "End (1-based)", "nt Length", "aa Length", "Stop Codon"]
        )
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.itemSelectionChanged.connect(self._on_selection_changed)

        for r_idx, orf in enumerate(self.orfs):
            vals = [
                orf.frame_label,
                orf.strand,
                str(orf.start_pos),
                str(orf.end_pos),
                str(orf.nt_length),
                str(orf.aa_length),
                "Yes" if orf.has_stop else "No",
            ]
            for c_idx, v in enumerate(vals):
                self.table.setItem(r_idx, c_idx, QTableWidgetItem(v))
        self.table.resizeColumnsToContents()

        self.detail_view = QPlainTextEdit(splitter)
        self.detail_view.setReadOnly(True)
        self.detail_view.setFont(QFont("Courier New", 10))
        splitter.setSizes([300, 180])

        bar = QHBoxLayout()
        copy_btn = QPushButton("Copy Selected AA FASTA", central)
        copy_btn.clicked.connect(self._copy_selected_fasta)
        bar.addWidget(copy_btn)

        if self._on_open_new_records is not None:
            open_aa_btn = QPushButton("Open Selected AA in New Window", central)
            open_aa_btn.clicked.connect(lambda: self._open_selected(as_protein=True))
            bar.addWidget(open_aa_btn)

            open_nt_btn = QPushButton("Open Selected nt in New Window", central)
            open_nt_btn.clicked.connect(lambda: self._open_selected(as_protein=False))
            bar.addWidget(open_nt_btn)

        if self._on_annotate_record is not None:
            ann_btn = QPushButton("Annotate Sequence with Selected ORF(s)", central)
            ann_btn.clicked.connect(self._annotate_selected)
            bar.addWidget(ann_btn)

        bar.addStretch(1)
        close_btn = QPushButton("Close", central)
        close_btn.clicked.connect(self.close)
        bar.addWidget(close_btn)
        lay.addLayout(bar)

        if self.orfs:
            self.table.selectRow(0)

    def _selected_orfs(self) -> list[OrfResult]:
        rows = sorted({idx.row() for idx in self.table.selectedIndexes()})
        return [self.orfs[r] for r in rows if 0 <= r < len(self.orfs)]

    def _on_selection_changed(self) -> None:
        sel = self._selected_orfs()
        if not sel:
            self.detail_view.clear()
            return
        orf = sel[0]
        self.detail_view.setPlainText(
            f">ORF_{orf.frame_label}_{orf.start_pos}_{orf.end_pos} ({orf.aa_length} aa)\n"
            f"{orf.aa_seq}\n\n"
            f"Nucleotide ({orf.nt_length} nt):\n{orf.nt_seq}"
        )

    def _copy_selected_fasta(self) -> None:
        sel = self._selected_orfs()
        if not sel:
            return
        blocks = [
            f">{self.record.name}_ORF_{o.frame_label}_{o.start_pos}_{o.end_pos}\n{o.aa_seq}"
            for o in sel
        ]
        QApplication.clipboard().setText("\n".join(blocks) + "\n")
        self.statusBar().showMessage(f"Copied {len(sel)} ORF AA sequence(s) to clipboard.")

    def _open_selected(self, as_protein: bool) -> None:
        sel = self._selected_orfs()
        if not sel or self._on_open_new_records is None:
            return
        recs = [
            SequenceRecord.from_str(
                f"{self.record.name}_ORF_{o.frame_label}_{o.start_pos}_{o.end_pos}",
                o.aa_seq if as_protein else o.nt_seq,
            )
            for o in sel
        ]
        kind = "AA" if as_protein else "nt"
        self._on_open_new_records(recs, f"{self.record.name}_ORFs_{kind}")

    def _annotate_selected(self) -> None:
        sel = self._selected_orfs()
        if not sel or self._on_annotate_record is None:
            return
        anns: list[SequenceAnnotation] = []
        for idx, o in enumerate(sel):
            s1, e1 = min(o.start_pos, o.end_pos), max(o.start_pos, o.end_pos)
            anns.append(
                SequenceAnnotation(
                    label=f"ORF({o.frame_label})",
                    name=f"ORF {o.frame_label} ({o.aa_length} aa)",
                    start=s1,
                    end=e1,
                    category="CDS",
                    color=ANNOTATION_COLOR_PALETTE[idx % len(ANNOTATION_COLOR_PALETTE)],
                    strand=o.strand,
                    segments=[(s1, e1)],
                    notes=f"Six-frame translation ORF: {o.nt_length} nt, {o.aa_length} aa",
                )
            )
        self._on_annotate_record(anns)
        self.statusBar().showMessage(f"Added {len(anns)} ORF annotation(s) to {self.record.name}.")
