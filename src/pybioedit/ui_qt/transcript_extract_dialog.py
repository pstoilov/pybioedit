"""Modal selection dialog for extracting spliced transcripts or individual exons (5'->3' sense)."""

from __future__ import annotations

from typing import Literal

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QButtonGroup,
    QDialog,
    QDialogButtonBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QMessageBox,
    QPushButton,
    QRadioButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from ..models import (
    SequenceRecord,
    SplicedTranscriptSpec,
    extract_spliced_isoforms,
    extract_transcript_exons,
    list_spliced_transcripts,
)

ExtractMode = Literal["transcripts", "exons"]


class QtTranscriptExtractDialog(QDialog):
    """Select one or more annotated transcripts to extract spliced transcripts or sense-oriented exons."""

    def __init__(
        self,
        record: SequenceRecord,
        specs: list[SplicedTranscriptSpec],
        *,
        mode: ExtractMode = "transcripts",
        allow_append_current: bool = True,
        parent=None,
    ):
        super().__init__(parent)
        self.record = record
        self.specs = list(specs)
        self.mode: ExtractMode = mode
        self.result_records: list[SequenceRecord] = []
        self.result_target: Literal["new", "append"] = "new"

        is_exons = mode == "exons"
        self.setWindowTitle(
            f"Extract Exons from Transcripts — {record.name}"
            if is_exons
            else f"Extract Spliced Transcripts — {record.name}"
        )
        self.resize(700, 420)

        root = QVBoxLayout(self)
        root.setSpacing(8)

        intro = (
            "Select transcripts whose exons will be extracted in 5'→3' sense orientation "
            "(each exon is labeled with transcript ID and exon number):"
            if is_exons
            else "Select annotated transcripts/CDS/mRNA features to splice (introns removed) "
            "into 5'→3' sense orientation:"
        )
        lbl = QLabel(intro, self)
        lbl.setWordWrap(True)
        root.addWidget(lbl)

        sel_bar = QHBoxLayout()
        btn_all = QPushButton("Select All", self)
        btn_all.clicked.connect(lambda: self._set_all_checked(True))
        btn_none = QPushButton("Select None", self)
        btn_none.clicked.connect(lambda: self._set_all_checked(False))
        sel_bar.addWidget(btn_all)
        sel_bar.addWidget(btn_none)
        sel_bar.addStretch(1)
        self.count_lbl = QLabel("", self)
        sel_bar.addWidget(self.count_lbl)
        root.addLayout(sel_bar)

        self.table = QTableWidget(len(self.specs), 5, self)
        self.table.setHorizontalHeaderLabels(
            ["Transcript / Feature", "Category", "Strand", "Exons", "Spliced Length (bp)"]
        )
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        hdr = self.table.horizontalHeader()
        hdr.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for col in (1, 2, 3, 4):
            hdr.setSectionResizeMode(col, QHeaderView.ResizeMode.ResizeToContents)

        for row, sp in enumerate(self.specs):
            it0 = QTableWidgetItem(sp.name)
            it0.setFlags(it0.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it0.setCheckState(Qt.CheckState.Checked)
            self.table.setItem(row, 0, it0)
            self.table.setItem(row, 1, QTableWidgetItem(sp.category))
            self.table.setItem(row, 2, QTableWidgetItem(f"{sp.strand} → sense"))
            self.table.setItem(row, 3, QTableWidgetItem(str(sp.exon_count)))
            self.table.setItem(row, 4, QTableWidgetItem(f"{sp.length:,}"))
        self.table.itemChanged.connect(lambda _it: self._update_count_label())
        root.addWidget(self.table, stretch=1)

        # Output destination choice
        dest_row = QHBoxLayout()
        dest_row.addWidget(QLabel("Destination:", self))
        self.dest_group = QButtonGroup(self)
        self.rb_new = QRadioButton("Open in new window", self)
        self.rb_append = QRadioButton("Append to current window", self)
        self.rb_new.setChecked(True)
        self.rb_append.setEnabled(allow_append_current)
        self.dest_group.addButton(self.rb_new)
        self.dest_group.addButton(self.rb_append)
        dest_row.addWidget(self.rb_new)
        dest_row.addWidget(self.rb_append)
        dest_row.addStretch(1)
        root.addLayout(dest_row)

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
            self,
        )
        ok_btn = buttons.button(QDialogButtonBox.StandardButton.Ok)
        if ok_btn is not None:
            ok_btn.setText("Extract Exons" if is_exons else "Extract Transcripts")
        buttons.accepted.connect(self._accept_selection)
        buttons.rejected.connect(self.reject)
        root.addWidget(buttons)

        self._update_count_label()

    def _set_all_checked(self, checked: bool) -> None:
        state = Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked
        self.table.blockSignals(True)
        for row in range(self.table.rowCount()):
            it = self.table.item(row, 0)
            if it is not None:
                it.setCheckState(state)
        self.table.blockSignals(False)
        self._update_count_label()

    def selected_indices(self) -> list[int]:
        out: list[int] = []
        for row in range(self.table.rowCount()):
            it = self.table.item(row, 0)
            if it is not None and it.checkState() == Qt.CheckState.Checked:
                out.append(row)
        return out

    def _update_count_label(self) -> None:
        idxs = self.selected_indices()
        if self.mode == "exons":
            total_ex = sum(self.specs[i].exon_count for i in idxs)
            self.count_lbl.setText(f"{len(idxs)}/{len(self.specs)} transcript(s) selected ({total_ex} exon(s))")
        else:
            self.count_lbl.setText(f"{len(idxs)}/{len(self.specs)} transcript(s) selected")

    def _accept_selection(self) -> None:
        idxs = self.selected_indices()
        if not idxs:
            QMessageBox.information(
                self,
                "Nothing Selected",
                "Check at least one transcript to extract.",
            )
            return
        if self.mode == "exons":
            self.result_records = extract_transcript_exons(self.record, selected_indices=idxs)
        else:
            self.result_records = extract_spliced_isoforms(self.record, selected_indices=idxs)
        self.result_target = "append" if self.rb_append.isChecked() else "new"
        self.accept()


def prompt_and_extract_transcripts_or_exons(
    record: SequenceRecord,
    *,
    mode: ExtractMode = "transcripts",
    allow_append_current: bool = True,
    parent=None,
) -> tuple[list[SequenceRecord], Literal["new", "append"]] | None:
    """Inspect `record` for transcript annotations, warn if none exist, or prompt to extract."""
    specs = list_spliced_transcripts(record)
    if not specs:
        title = "Extract Exons from Transcripts" if mode == "exons" else "Extract Spliced Transcripts"
        QMessageBox.information(
            parent,
            title,
            f"No suitable transcript annotations (mRNA, CDS, transcript, ORF, ncRNA, or "
            f"multi-segment Exon features) were found on '{record.name}'.\n\n"
            "Annotate coding/transcript regions (or import a GenBank / UCSC / Ensembl / "
            "SnapGene file with transcript annotations) and try again.",
        )
        return None

    dlg = QtTranscriptExtractDialog(
        record,
        specs,
        mode=mode,
        allow_append_current=allow_append_current,
        parent=parent,
    )
    if dlg.exec() != QDialog.DialogCode.Accepted or not dlg.result_records:
        return None
    return dlg.result_records, dlg.result_target
