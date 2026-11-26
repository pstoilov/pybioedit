"""PySide6 Contig Assembly (OLC) Dialog for Sanger & ONT reads."""

from __future__ import annotations

from typing import Callable

from PySide6.QtCore import QSize
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (
    QCheckBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QToolBar,
    QVBoxLayout,
)

from ..io.registry import read_sequence_file
from ..models import ContigAssemblyConfig, SequenceRecord
from ..tools.contig_assembler import assemble_contigs
from .icons import get_qicon


class QtContigAssemblyDialog(QDialog):
    """PySide6 overlap-layout-consensus (OLC) contig assembler dialog."""

    def __init__(
        self,
        initial_reads: list[SequenceRecord] | None = None,
        on_open_contig: Callable[[list[SequenceRecord], str], None] | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self._reads: list[SequenceRecord] = [r.clone() for r in initial_reads] if initial_reads else []
        self._on_open_contig = on_open_contig
        self.setWindowTitle("PyBioEdit (Qt) — Contig Assembly (OLC)")
        self.resize(780, 480)

        lay = QVBoxLayout(self)

        tb = QToolBar(self)
        tb.setIconSize(QSize(18, 18))
        for key, lbl, slot in (
            ("file.open", "Load Reads", self._load_reads),
            ("edit.delete", "Clear", self._clear_reads),
            ("tool.contig", "Assemble", self.run_assembly),
        ):
            act = QAction(get_qicon(key), lbl, self)
            act.triggered.connect(slot)
            tb.addAction(act)
        lay.addWidget(tb)

        params = QHBoxLayout()
        params.addWidget(QLabel("Min Overlap:", self))
        self.ov_sb = QSpinBox(self)
        self.ov_sb.setRange(5, 500)
        self.ov_sb.setValue(20)
        params.addWidget(self.ov_sb)

        params.addWidget(QLabel("Min Identity:", self))
        self.id_sb = QDoubleSpinBox(self)
        self.id_sb.setRange(0.50, 1.00)
        self.id_sb.setSingleStep(0.05)
        self.id_sb.setValue(0.80)
        params.addWidget(self.id_sb)

        self.rc_chk = QCheckBox("Allow RevComp", self)
        self.rc_chk.setChecked(True)
        params.addWidget(self.rc_chk)

        self.cons_chk = QCheckBox("Include Consensus", self)
        self.cons_chk.setChecked(True)
        params.addWidget(self.cons_chk)
        params.addStretch(1)
        lay.addLayout(params)

        self.reads_list = QListWidget(self)
        lay.addWidget(self.reads_list, stretch=1)
        self._refresh_list()

        self.status_lbl = QLabel(f"{len(self._reads)} read(s) loaded.", self)
        lay.addWidget(self.status_lbl)

        bar = QHBoxLayout()
        bar.addStretch(1)
        asm_btn = QPushButton("Assemble Contigs", self)
        asm_btn.clicked.connect(self.run_assembly)
        bar.addWidget(asm_btn)
        close_btn = QPushButton("Close", self)
        close_btn.clicked.connect(self.close)
        bar.addWidget(close_btn)
        lay.addLayout(bar)

    def _refresh_list(self) -> None:
        self.reads_list.clear()
        for r in self._reads:
            self.reads_list.addItem(f"{r.name} ({len(r.ungapped_sequence_str)} bp)")

    def _load_reads(self) -> None:
        paths, _ = QFileDialog.getOpenFileNames(
            self, "Load Sequencing Reads", "", "FASTA/FASTQ (*.fa *.fasta *.fq *.fastq);;All Files (*)"
        )
        for p in paths:
            try:
                self._reads.extend(read_sequence_file(p))
            except Exception as exc:
                QMessageBox.warning(self, "Read Load Error", f"{p}: {exc}")
        self._refresh_list()
        self.status_lbl.setText(f"{len(self._reads)} read(s) loaded.")

    def _clear_reads(self) -> None:
        self._reads.clear()
        self._refresh_list()
        self.status_lbl.setText("Cleared input reads.")

    def run_assembly(self) -> None:
        if len(self._reads) < 2:
            QMessageBox.information(self, "Need More Reads", "Load at least 2 reads to assemble.")
            return
        cfg = ContigAssemblyConfig(
            min_overlap=int(self.ov_sb.value()),
            min_identity=float(self.id_sb.value()),
            allow_reverse_complement=bool(self.rc_chk.isChecked()),
            include_consensus_in_alignment=bool(self.cons_chk.isChecked()),
        )
        res = assemble_contigs(self._reads, cfg)
        if not res.contigs:
            self.status_lbl.setText("No contigs assembled.")
            return
        first = res.contigs[0]
        records = (
            [first.consensus_record] + list(first.aligned_records)
            if (cfg.include_consensus_in_alignment and first.consensus_record is not None)
            else list(first.aligned_records)
        )
        self.status_lbl.setText(
            f"Assembled {len(res.contigs)} contig(s); opening {first.contig_id} ({len(records)} rows)."
        )
        if self._on_open_contig is not None:
            self._on_open_contig(records, first.contig_id)
