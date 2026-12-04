"""PySide6 parameter forms, async QThread job runner, BLAST alignment viewer, and UCSC track search."""

from __future__ import annotations

import csv
import re
import threading
from typing import Any, Callable

from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from ..config.preferences import UserPreferences
from ..constants import ANNOTATION_COLOR_PALETTE
from ..models import SequenceAnnotation, SequenceRecord
from ..tools.base import BaseToolPlugin, ToolCancelledError, ToolJobResult, ToolJobSpec
from ..tools.primer3_config import default_primer_name
from ..tools.local_blast import (
    BlastHspDetail,
    format_blast_hsp_alignment,
    parse_blast_xml_hsp_details,
)
from ..tools.remote.ncbi_blast import (
    fetch_ncbi_subject_record,
    fetch_ncbi_subject_records,
)
from ..tools.remote.ucsc_api import (
    UcscTrackInfo,
    fetch_ucsc_genome_tracks,
    parse_ucsc_region,
)


class _ToolWorkerThread(QThread):
    progress = Signal(str)
    finished_ok = Signal()
    failed = Signal(str, bool)

    def __init__(
        self,
        plugin: BaseToolPlugin,
        spec: ToolJobSpec,
        preferences: UserPreferences,
        cancel_event: threading.Event,
        parent=None,
    ):
        super().__init__(parent)
        self.plugin = plugin
        self.spec = spec
        self.preferences = preferences
        self.cancel_event = cancel_event
        self.result_value: ToolJobResult | None = None

    def run(self) -> None:
        try:
            self.result_value = self.plugin.run(
                self.spec,
                prefs=self.preferences,
                cancel_event=self.cancel_event,
                progress_cb=lambda msg: self.progress.emit(str(msg)),
            )
            self.finished_ok.emit()
        except ToolCancelledError as exc:
            self.failed.emit(str(exc), True)
        except Exception as exc:
            self.failed.emit(str(exc), False)


class _CallableWorkerThread(QThread):
    finished_ok = Signal()
    failed = Signal(str)

    def __init__(self, fn: Callable[[], Any], parent=None):
        super().__init__(parent)
        self._fn = fn
        self.result_value: Any = None

    def run(self) -> None:
        try:
            self.result_value = self._fn()
            self.finished_ok.emit()
        except Exception as exc:
            self.failed.emit(str(exc))


class QtToolParameterDialog(QDialog):
    """PySide6 parameter dialog for NCBI Online BLAST, Local BLAST+, UCSC Genome Browser, and pLannotate."""

    def __init__(
        self,
        tool_id: str,
        title: str,
        records: list[SequenceRecord],
        default_record_index: int = 0,
        parent=None,
    ):
        super().__init__(parent)
        self.tool_id = tool_id
        self.records = records
        self.result_spec: ToolJobSpec | None = None

        self.setWindowTitle(f"PyBioEdit (Qt) — {title}")
        self.resize(560, 520 if tool_id == "ucsc_api" else 340)

        root = QVBoxLayout(self)
        form = QFormLayout()
        root.addLayout(form)

        self.target_cb: QComboBox | None = None
        if tool_id != "ucsc_api" and records:
            self.target_cb = QComboBox(self)
            for idx, r in enumerate(records):
                self.target_cb.addItem(f"{idx + 1}: {r.name}")
            self.target_cb.setCurrentIndex(max(0, min(len(records) - 1, default_record_index)))
            form.addRow("Target Sequence:", self.target_cb)

        self._fields: dict[str, Any] = {}

        if tool_id in ("blastn", "ncbi_blast"):
            prog_cb = QComboBox(self)
            prog_cb.addItems(["blastn", "blastp", "blastx", "tblastn", "tblastx"])
            self._fields["program"] = prog_cb
            form.addRow("Program:", prog_cb)

            if tool_id == "ncbi_blast":
                db_cb = QComboBox(self)
                db_cb.setEditable(True)
                db_cb.addItems(["core_nt", "nt", "nr", "refseq_rna", "refseq_select_rna"])
                self._fields["database"] = db_cb
                form.addRow("Database:", db_cb)
            else:
                db_row = QHBoxLayout()
                db_ed = QLineEdit(self)
                self._fields["db_path"] = db_ed
                db_row.addWidget(db_ed, stretch=1)
                br = QPushButton("Browse...", self)
                br.clicked.connect(self._browse_blast_db)
                db_row.addWidget(br)
                form.addRow("Local DB Path:", db_row)

            ev_ed = QLineEdit("1e-3", self)
            id_ed = QLineEdit("0.0", self)
            mh_ed = QLineEdit("20", self)
            self._fields["evalue"] = ev_ed
            self._fields["min_identity"] = id_ed
            self._fields["max_target_seqs"] = mh_ed
            form.addRow("E-value Cutoff:", ev_ed)
            form.addRow("Min Identity (%):", id_ed)
            form.addRow("Max Hits:", mh_ed)

        elif tool_id == "plannotate":
            chk = QCheckBox("Force circular plasmid topology", self)
            self._fields["force_circular"] = chk
            form.addRow("", chk)

        elif tool_id == "ucsc_api":
            genome_row = QHBoxLayout()
            genome_cb = QComboBox(self)
            genome_cb.setEditable(True)
            genome_cb.addItems(["hg38", "hg19", "mm39", "mm10", "rn7", "danRer11", "dm6", "ce11", "sacCer3"])
            self._fields["genome"] = genome_cb
            genome_row.addWidget(genome_cb)
            self._ucsc_load_btn = QPushButton("Load Tracks", self)
            self._ucsc_load_btn.clicked.connect(self._load_ucsc_tracks)
            genome_row.addWidget(self._ucsc_load_btn)
            genome_row.addStretch(1)
            form.addRow("Genome Assembly:", genome_row)

            region_ed = QLineEdit("chr11:5225464-5227071", self)
            self._fields["region"] = region_ed
            form.addRow("Region (chrom:start-end):", region_ed)

            zb_chk = QCheckBox("Start position is 0-based (BED / UCSC API native)", self)
            self._fields["is_zero_based"] = zb_chk
            form.addRow("", zb_chk)

            # Selected tracks
            self._ucsc_selected_tracks: list[str] = ["ncbiRefSeq"]
            self._ucsc_available_tracks: list[UcscTrackInfo] = []
            self._ucsc_filtered_tracks: list[UcscTrackInfo] = []

            sel_grp = QGroupBox("Selected Annotation Tracks", self)
            sel_lay = QVBoxLayout(sel_grp)
            self._ucsc_sel_list = QListWidget(sel_grp)
            self._ucsc_sel_list.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
            sel_lay.addWidget(self._ucsc_sel_list)

            sel_ctrl = QHBoxLayout()
            self._ucsc_manual_ed = QLineEdit(sel_grp)
            self._ucsc_manual_ed.setPlaceholderText("Track ID (e.g. cpgIslandExt)")
            sel_ctrl.addWidget(self._ucsc_manual_ed, stretch=1)
            add_id_btn = QPushButton("Add ID", sel_grp)
            add_id_btn.clicked.connect(self._add_manual_track)
            sel_ctrl.addWidget(add_id_btn)
            rem_btn = QPushButton("Remove", sel_grp)
            rem_btn.clicked.connect(self._remove_selected_tracks)
            sel_ctrl.addWidget(rem_btn)
            clr_btn = QPushButton("Clear", sel_grp)
            clr_btn.clicked.connect(self._clear_tracks)
            sel_ctrl.addWidget(clr_btn)
            sel_lay.addLayout(sel_ctrl)
            root.addWidget(sel_grp)
            self._refresh_selected_tracks()

            # Search available tracks
            srch_grp = QGroupBox("Search Available UCSC Tracks", self)
            srch_lay = QVBoxLayout(srch_grp)
            self._ucsc_filter_ed = QLineEdit(srch_grp)
            self._ucsc_filter_ed.setPlaceholderText("Filter tracks by ID, label, or group...")
            self._ucsc_filter_ed.textChanged.connect(self._filter_ucsc_tracks)
            srch_lay.addWidget(self._ucsc_filter_ed)

            self._ucsc_avail_list = QListWidget(srch_grp)
            self._ucsc_avail_list.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
            self._ucsc_avail_list.itemDoubleClicked.connect(lambda _it: self._add_selected_available_tracks())
            srch_lay.addWidget(self._ucsc_avail_list)

            srch_bar = QHBoxLayout()
            add_sel_btn = QPushButton("Add Selected Track(s)", srch_grp)
            add_sel_btn.clicked.connect(self._add_selected_available_tracks)
            srch_bar.addWidget(add_sel_btn)
            self._ucsc_status_lbl = QLabel("Click 'Load Tracks' to search UCSC tracks.", srch_grp)
            srch_bar.addWidget(self._ucsc_status_lbl, stretch=1)
            srch_lay.addLayout(srch_bar)
            root.addWidget(srch_grp)

        btn_bar = QHBoxLayout()
        btn_bar.addStretch(1)
        run_btn = QPushButton("Run", self)
        run_btn.setDefault(True)
        run_btn.clicked.connect(self._on_submit)
        btn_bar.addWidget(run_btn)
        cancel_btn = QPushButton("Cancel", self)
        cancel_btn.clicked.connect(self.reject)
        btn_bar.addWidget(cancel_btn)
        root.addLayout(btn_bar)

    def _browse_blast_db(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Select BLAST Database File")
        if path:
            for ext in (".nin", ".nsq", ".nhr", ".pin", ".psq", ".phr", ".ndb", ".pdb"):
                if path.lower().endswith(ext):
                    path = path[: -len(ext)]
                    break
            self._fields["db_path"].setText(path)

    def _refresh_selected_tracks(self) -> None:
        self._ucsc_sel_list.clear()
        for t in self._ucsc_selected_tracks:
            self._ucsc_sel_list.addItem(t)

    def _add_track_id(self, tid: str) -> None:
        clean = (tid or "").strip()
        if clean and clean not in self._ucsc_selected_tracks:
            self._ucsc_selected_tracks.append(clean)
            self._refresh_selected_tracks()

    def _add_manual_track(self) -> None:
        for part in self._ucsc_manual_ed.text().split(","):
            self._add_track_id(part)
        self._ucsc_manual_ed.clear()

    def _remove_selected_tracks(self) -> None:
        rows = sorted({idx.row() for idx in self._ucsc_sel_list.selectedIndexes()}, reverse=True)
        for r in rows:
            if 0 <= r < len(self._ucsc_selected_tracks):
                self._ucsc_selected_tracks.pop(r)
        self._refresh_selected_tracks()

    def _clear_tracks(self) -> None:
        self._ucsc_selected_tracks.clear()
        self._refresh_selected_tracks()

    def _filter_ucsc_tracks(self) -> None:
        q = self._ucsc_filter_ed.text().strip().lower()
        if not q:
            self._ucsc_filtered_tracks = list(self._ucsc_available_tracks)
        else:
            self._ucsc_filtered_tracks = [
                t
                for t in self._ucsc_available_tracks
                if q in t.track_id.lower()
                or q in t.short_label.lower()
                or q in t.long_label.lower()
                or q in t.group.lower()
            ]
        max_display = 500
        shown = self._ucsc_filtered_tracks[:max_display]
        labels = [
            f"{t.track_id} — {t.short_label}{f' [{t.group}]' if t.group else ''}"
            for t in shown
        ]
        self._ucsc_avail_list.setUpdatesEnabled(False)
        try:
            self._ucsc_avail_list.clear()
            if labels:
                self._ucsc_avail_list.addItems(labels)
        finally:
            self._ucsc_avail_list.setUpdatesEnabled(True)

        total_m = len(self._ucsc_filtered_tracks)
        if total_m > max_display:
            self._ucsc_status_lbl.setText(
                f"Showing {max_display} of {total_m} matching tracks — type in Filter to narrow."
            )
        elif self._ucsc_available_tracks:
            self._ucsc_status_lbl.setText(f"Showing {total_m} of {len(self._ucsc_available_tracks)} track(s).")

    def _add_selected_available_tracks(self) -> None:
        for idx in self._ucsc_avail_list.selectedIndexes():
            r = idx.row()
            if 0 <= r < len(self._ucsc_filtered_tracks):
                self._add_track_id(self._ucsc_filtered_tracks[r].track_id)

    def _load_ucsc_tracks(self) -> None:
        genome = self._fields["genome"].currentText().strip()
        if not genome:
            return
        self._ucsc_load_btn.setEnabled(False)
        self._ucsc_status_lbl.setText(f"Loading tracks for {genome}...")

        worker = _CallableWorkerThread(lambda: fetch_ucsc_genome_tracks(genome), parent=self)
        self._track_worker = worker

        def _done() -> None:
            self._ucsc_load_btn.setEnabled(True)
            tracks = worker.result_value or []
            self._ucsc_available_tracks = tracks
            self._filter_ucsc_tracks()

        def _err(msg: str) -> None:
            self._ucsc_load_btn.setEnabled(True)
            self._ucsc_status_lbl.setText(f"Failed: {msg}")

        worker.finished_ok.connect(_done)
        worker.failed.connect(_err)
        worker.start()

    def _on_submit(self) -> None:
        params: dict[str, Any] = {}
        try:
            if self.tool_id in ("blastn", "ncbi_blast"):
                params["program"] = self._fields["program"].currentText().strip()
                if "database" in self._fields:
                    params["database"] = self._fields["database"].currentText().strip()
                if "db_path" in self._fields:
                    params["db_path"] = self._fields["db_path"].text().strip()
                params["evalue"] = float(self._fields["evalue"].text().strip())
                params["min_identity"] = float(self._fields["min_identity"].text().strip())
                params["max_target_seqs"] = int(self._fields["max_target_seqs"].text().strip())
            elif self.tool_id == "plannotate":
                params["force_circular"] = bool(self._fields["force_circular"].isChecked())
            elif self.tool_id == "ucsc_api":
                genome = self._fields["genome"].currentText().strip()
                region_str = self._fields["region"].text().strip()
                is_zero_based = bool(self._fields["is_zero_based"].isChecked())
                parse_ucsc_region(region_str, is_zero_based=is_zero_based)
                params["genome"] = genome
                params["region"] = region_str
                params["is_zero_based"] = is_zero_based
                params["tracks"] = list(self._ucsc_selected_tracks)
        except ValueError as exc:
            QMessageBox.warning(self, "Invalid Parameter", str(exc))
            return

        target_idx = self.target_cb.currentIndex() if self.target_cb is not None else 0
        self.result_spec = ToolJobSpec(
            tool_id=self.tool_id,
            records=[r.clone() for r in self.records],
            params=params,
            target_record_index=max(0, target_idx),
        )
        self.accept()


class QtBlastAlignmentViewerDialog(QDialog):
    """PySide6 pairwise BLAST Query-Subject alignment viewer with annotated subject retrieval."""

    def __init__(
        self,
        hsp: BlastHspDetail,
        program: str = "blastn",
        preferences: UserPreferences | None = None,
        on_open_new_records: Callable[[list[SequenceRecord], str], None] | None = None,
        on_append_records: Callable[[list[SequenceRecord]], None] | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.hsp = hsp
        self.program = program
        self.preferences = preferences
        self.on_open_new_records = on_open_new_records
        self.on_append_records = on_append_records

        acc = hsp.hit_accession or hsp.hit_id or "Subject"
        self.setWindowTitle(f"BLAST Alignment — {hsp.query_name} vs {acc}")
        self.resize(820, 460)

        lay = QVBoxLayout(self)
        lay.addWidget(QLabel(f"<b>Subject:</b> {acc} — {hsp.hit_def[:100]}", self))
        lay.addWidget(
            QLabel(
                f"Query: {hsp.query_name} ({hsp.q_from}..{hsp.q_to}) | "
                f"Subject: {hsp.h_from}..{hsp.h_to} ({hsp.strand}) | "
                f"Identity: {hsp.pct_identity:.1f}% ({hsp.identity}/{hsp.align_len}) | "
                f"E-value: {hsp.evalue:.2e} | Bit Score: {hsp.bit_score:.1f}",
                self,
            )
        )

        self.aln_view = QPlainTextEdit(self)
        self.aln_view.setReadOnly(True)
        self.aln_view.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.aln_view.setFont(QFont("Courier New", 10))
        self.aln_view.setPlainText(format_blast_hsp_alignment(hsp))
        lay.addWidget(self.aln_view, stretch=1)

        self.status_lbl = QLabel("Ready", self)
        lay.addWidget(self.status_lbl)

        bar = QHBoxLayout()
        self.ret_new_btn = QPushButton("Retrieve Annotated Subject (New Window)", self)
        self.ret_new_btn.clicked.connect(lambda: self._retrieve_subject(True))
        bar.addWidget(self.ret_new_btn)

        if self.on_append_records is not None:
            self.ret_app_btn = QPushButton("Retrieve & Append to Alignment", self)
            self.ret_app_btn.clicked.connect(lambda: self._retrieve_subject(False))
            bar.addWidget(self.ret_app_btn)
        else:
            self.ret_app_btn = None

        copy_btn = QPushButton("Copy Alignment", self)
        copy_btn.clicked.connect(self._copy_alignment)
        bar.addWidget(copy_btn)
        bar.addStretch(1)
        close_btn = QPushButton("Close", self)
        close_btn.clicked.connect(self.close)
        bar.addWidget(close_btn)
        lay.addLayout(bar)

    def _copy_alignment(self) -> None:
        QApplication.clipboard().setText(self.aln_view.toPlainText())
        self.status_lbl.setText("Copied pairwise alignment to clipboard.")

    def _retrieve_subject(self, open_new: bool) -> None:
        self.ret_new_btn.setEnabled(False)
        if self.ret_app_btn is not None:
            self.ret_app_btn.setEnabled(False)
        self.status_lbl.setText(f"Retrieving annotated subject {self.hsp.hit_accession} from NCBI...")

        worker = _CallableWorkerThread(
            lambda: fetch_ncbi_subject_record(self.hsp, program=self.program, prefs=self.preferences),
            parent=self,
        )
        self._fetch_worker = worker

        def _done() -> None:
            self.ret_new_btn.setEnabled(True)
            if self.ret_app_btn is not None:
                self.ret_app_btn.setEnabled(True)
            rec = worker.result_value
            if rec is None:
                return
            if open_new and self.on_open_new_records is not None:
                self.on_open_new_records([rec], f"NCBI Subject: {rec.name}")
            elif self.on_append_records is not None:
                self.on_append_records([rec])
            self.status_lbl.setText(f"Retrieved {rec.name} ({len(rec.annotations)} annotation(s)).")

        def _err(msg: str) -> None:
            self.ret_new_btn.setEnabled(True)
            if self.ret_app_btn is not None:
                self.ret_app_btn.setEnabled(True)
            self.status_lbl.setText(f"Retrieval failed: {msg}")
            QMessageBox.critical(self, "NCBI Retrieval Failed", msg)

        worker.finished_ok.connect(_done)
        worker.failed.connect(_err)
        worker.start()


class QtToolJobRunnerDialog(QDialog):
    """Non-blocking PySide6 job runner with QThread execution, results table, BLAST & UCSC actions."""

    def __init__(
        self,
        plugin: BaseToolPlugin,
        spec: ToolJobSpec,
        preferences: UserPreferences,
        on_apply_annotations: Callable[[dict[str, list[SequenceAnnotation]]], None] | None = None,
        on_open_new_records: Callable[[list[SequenceRecord], str], None] | None = None,
        on_append_records: Callable[[list[SequenceRecord]], None] | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.plugin = plugin
        self.spec = spec
        self.preferences = preferences
        self.on_apply_annotations = on_apply_annotations
        self.on_open_new_records = on_open_new_records
        self.on_append_records = on_append_records

        self._cancel_event = threading.Event()
        self.job_result: ToolJobResult | None = None
        self._blast_hsps: list[BlastHspDetail] = []

        self.setWindowTitle(f"PyBioEdit (Qt) — {plugin.display_name}")
        self._is_primer3 = plugin.tool_id == "primer3_core"
        self.resize(1080, 720) if self._is_primer3 else self.resize(920, 480)
        self._primer3_stats = None
        self._primer_custom_names: dict[tuple[int, str], str] = {}
        self._current_stats_set_num: int | None = None
        self._updating_name_fields: bool = False

        lay = QVBoxLayout(self)
        top = QHBoxLayout()
        self.status_lbl = QLabel(f"Starting {plugin.display_name}...", self)
        top.addWidget(self.status_lbl, stretch=1)
        self.cancel_btn = QPushButton("Cancel Job", self)
        self.cancel_btn.clicked.connect(self._on_cancel)
        top.addWidget(self.cancel_btn)
        lay.addLayout(top)

        self.progress = QProgressBar(self)
        self.progress.setRange(0, 0)
        lay.addWidget(self.progress)

        self.table = QTableWidget(self)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)

        if self._is_primer3:
            splitter = QSplitter(Qt.Orientation.Vertical, self)
            splitter.addWidget(self.table)

            self.stats_box = QGroupBox("Primer Names & Pair / Triple Statistics", splitter)
            stats_lay = QVBoxLayout(self.stats_box)
            stats_lay.setContentsMargins(6, 6, 6, 6)

            name_row = QHBoxLayout()
            self.fwd_name_lbl = QLabel("Forward Name:", self.stats_box)
            self.fwd_name_ed = QLineEdit(self.stats_box)
            self.fwd_name_ed.setPlaceholderText("<seq8>_P1_F")
            self.fwd_name_ed.textEdited.connect(lambda txt: self._on_primer_name_edited("F", txt))
            name_row.addWidget(self.fwd_name_lbl)
            name_row.addWidget(self.fwd_name_ed, stretch=1)

            self.rev_name_lbl = QLabel("Reverse Name:", self.stats_box)
            self.rev_name_ed = QLineEdit(self.stats_box)
            self.rev_name_ed.setPlaceholderText("<seq8>_P1_R")
            self.rev_name_ed.textEdited.connect(lambda txt: self._on_primer_name_edited("R", txt))
            name_row.addWidget(self.rev_name_lbl)
            name_row.addWidget(self.rev_name_ed, stretch=1)

            self.probe_name_lbl = QLabel("Probe Name:", self.stats_box)
            self.probe_name_ed = QLineEdit(self.stats_box)
            self.probe_name_ed.setPlaceholderText("<seq8>_P1_Probe")
            self.probe_name_ed.textEdited.connect(lambda txt: self._on_primer_name_edited("Probe", txt))
            name_row.addWidget(self.probe_name_lbl)
            name_row.addWidget(self.probe_name_ed, stretch=1)
            self.probe_name_lbl.setVisible(False)
            self.probe_name_ed.setVisible(False)
            stats_lay.addLayout(name_row)

            self.oligo_stats_table = QTableWidget(0, 11, self.stats_box)
            self.oligo_stats_table.setHorizontalHeaderLabels(
                [
                    "Oligo",
                    "Primer Name",
                    "Span",
                    "Len (nt)",
                    "Tm (°C)",
                    "GC%",
                    "Penalty",
                    "Self Any",
                    "Self 3' End",
                    "Hairpin",
                    "3' Stability",
                ]
            )
            self.oligo_stats_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
            self.oligo_stats_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
            self.oligo_stats_table.setMaximumHeight(135)
            stats_lay.addWidget(self.oligo_stats_table)

            self.pair_stats_lbl = QLabel("Select a primer/probe set above to view combination statistics.", self.stats_box)
            self.pair_stats_lbl.setWordWrap(True)
            self.pair_stats_lbl.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            stats_lay.addWidget(self.pair_stats_lbl)

            self.explain_lbl = QLabel("", self.stats_box)
            self.explain_lbl.setWordWrap(True)
            self.explain_lbl.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            self.explain_lbl.setVisible(False)
            stats_lay.addWidget(self.explain_lbl)

            splitter.addWidget(self.stats_box)
            splitter.setSizes([340, 260])
            lay.addWidget(splitter, stretch=1)
            self.table.itemSelectionChanged.connect(self._update_primer3_stats_panel)
        else:
            lay.addWidget(self.table, stretch=1)

        self.action_bar = QHBoxLayout()
        self.action_bar.addStretch(1)
        close_btn = QPushButton("Close", self)
        close_btn.clicked.connect(self.close)
        self.action_bar.addWidget(close_btn)
        lay.addLayout(self.action_bar)

        self._worker = _ToolWorkerThread(plugin, spec, preferences, self._cancel_event, parent=self)
        self._worker.progress.connect(self.status_lbl.setText)
        self._worker.finished_ok.connect(lambda: self._on_finished(self._worker.result_value) if self._worker.result_value is not None else None)
        self._worker.failed.connect(self._on_failed)
        self._worker.start()

    def _on_cancel(self) -> None:
        self._cancel_event.set()
        self.status_lbl.setText("Cancelling...")
        self.cancel_btn.setEnabled(False)

    def _on_failed(self, msg: str, cancelled: bool) -> None:
        self.progress.setRange(0, 1)
        self.cancel_btn.setEnabled(False)
        self.status_lbl.setText("Cancelled." if cancelled else f"Failed: {msg}")
        if not cancelled:
            QMessageBox.critical(self, f"{self.plugin.display_name} Error", msg)

    def _on_finished(self, result: ToolJobResult) -> None:
        self.job_result = result
        self.progress.setRange(0, 1)
        self.progress.setValue(1)
        self.cancel_btn.setEnabled(False)
        self.status_lbl.setText(result.summary or f"{self.plugin.display_name} completed.")

        if result.columns:
            self.table.setColumnCount(len(result.columns))
            self.table.setHorizontalHeaderLabels(result.columns)
            self.table.setRowCount(len(result.tabular_rows))
            for r_idx, row_vals in enumerate(result.tabular_rows):
                for c_idx, val in enumerate(row_vals):
                    self.table.setItem(r_idx, c_idx, QTableWidgetItem(str(val)))
            self.table.resizeColumnsToContents()

        is_blast = self.plugin.tool_id in ("ncbi_blast", "blastn")
        if is_blast and result.raw_stdout:
            try:
                self._blast_hsps = parse_blast_xml_hsp_details(
                    result.raw_stdout,
                    max_evalue=float(self.spec.params.get("evalue", 1e-3)),
                    min_identity_pct=float(self.spec.params.get("min_identity", 0.0)),
                )
            except Exception:
                self._blast_hsps = []
            if self._blast_hsps:
                self.table.itemDoubleClicked.connect(lambda _it: self._open_selected_alignment())
                self._insert_action_button("View Alignment...", self._open_selected_alignment)
                if self.on_apply_annotations is not None:
                    self._insert_action_button(
                        "Annotate Query with Selected Hit Position(s)",
                        self._annotate_query_selected_hits,
                    )
                if self.plugin.tool_id == "ncbi_blast":
                    self._insert_action_button(
                        "Retrieve Selected Subject(s)...",
                        self._retrieve_selected_subjects,
                    )

        total_anns = sum(len(v) for v in result.added_annotations.values())
        if total_anns > 0 and self.on_apply_annotations is not None and not is_blast:
            if self.plugin.tool_id == "primer3_core":
                if self.table.rowCount() > 0:
                    self.table.selectRow(0)
                self._insert_action_button(
                    "Annotate Selected Primers/Probes",
                    self._apply_selected_primer3_annotations,
                )
            else:
                self._insert_action_button(
                    f"Apply {total_anns} Annotation(s) to Sequence",
                    lambda: self._apply_all_annotations(result.added_annotations),
                )

        if self._is_primer3:
            self._primer3_stats = result.metadata.get("primer3_stats") if result.metadata else None
            if self.table.rowCount() > 0 and not self.table.selectedIndexes():
                self.table.selectRow(0)
            self._update_primer3_stats_panel()

        if result.tabular_rows and self.plugin.tool_id == "primer3_core":
            self._insert_action_button(
                "Add Selected Primers/Probes to Alignment",
                self._export_primer3_to_alignment,
            )

        if result.columns and result.tabular_rows:
            self._insert_action_button("Export Table (TSV/CSV)", self._export_table)

        if result.new_records:
            if self.on_open_new_records is not None:
                self._insert_action_button(
                    f"Open {len(result.new_records)} Sequence(s) in New Window",
                    lambda: self.on_open_new_records(result.new_records, self.plugin.display_name),
                )
            if self.on_append_records is not None:
                self._insert_action_button(
                    "Append to Current Alignment",
                    lambda: self.on_append_records(result.new_records),
                )

    def _insert_action_button(self, text: str, slot: Callable[[], None]) -> QPushButton:
        btn = QPushButton(text, self)
        btn.clicked.connect(slot)
        self.action_bar.insertWidget(0, btn)
        return btn

    def _selected_hsps(self) -> list[BlastHspDetail]:
        rows = sorted({idx.row() for idx in self.table.selectedIndexes()})
        return [self._blast_hsps[r] for r in rows if 0 <= r < len(self._blast_hsps)]

    def _open_selected_alignment(self) -> None:
        sel = self._selected_hsps()
        hsp = sel[0] if sel else (self._blast_hsps[0] if self._blast_hsps else None)
        if hsp is None:
            return
        prog = str(self.spec.params.get("program") or "blastn").strip().lower()
        dlg = QtBlastAlignmentViewerDialog(
            hsp,
            program=prog,
            preferences=self.preferences,
            on_open_new_records=self.on_open_new_records,
            on_append_records=self.on_append_records,
            parent=self,
        )
        dlg.show()
        self._aln_dlg = dlg

    def _annotate_query_selected_hits(self) -> None:
        if self.on_apply_annotations is None:
            return
        sel = self._selected_hsps()
        if not sel:
            QMessageBox.information(self, "No Hit Selected", "Select one or more BLAST rows first.")
            return
        ann_map: dict[str, list[SequenceAnnotation]] = {}
        for idx, hsp in enumerate(sel):
            s_1, e_1 = max(1, hsp.query_start), max(1, hsp.query_end)
            short = (hsp.hit_accession or "Hit").strip()
            ann_map.setdefault(hsp.query_name, []).append(
                SequenceAnnotation(
                    label=short[:12],
                    name=short,
                    start=s_1,
                    end=e_1,
                    category="BLAST Hit",
                    color=ANNOTATION_COLOR_PALETTE[idx % len(ANNOTATION_COLOR_PALETTE)],
                    strand=hsp.strand,
                    segments=[(s_1, e_1)],
                    notes=f"Subject: {hsp.hit_def} ({hsp.h_from}..{hsp.h_to})",
                )
            )
        self.on_apply_annotations(ann_map)
        self.status_lbl.setText(f"Annotated query with {len(sel)} selected BLAST hit(s).")

    def _retrieve_selected_subjects(self) -> None:
        sel = self._selected_hsps()
        if not sel:
            QMessageBox.information(self, "No Hit Selected", "Select one or more BLAST rows first.")
            return
        prog = str(self.spec.params.get("program") or "blastn").strip().lower()
        self.status_lbl.setText(f"Retrieving {len(sel)} selected subject(s) from NCBI...")
        worker = _CallableWorkerThread(
            lambda: fetch_ncbi_subject_records(sel, program=prog, prefs=self.preferences),
            parent=self,
        )
        self._batch_worker = worker

        def _done() -> None:
            recs = worker.result_value or []
            if recs and self.on_open_new_records is not None:
                self.on_open_new_records(recs, f"NCBI BLAST Subjects ({len(recs)})")
            self.status_lbl.setText(f"Retrieved {len(recs)} annotated subject sequence(s).")

        worker.finished_ok.connect(_done)
        worker.failed.connect(lambda m: QMessageBox.critical(self, "NCBI Retrieval Failed", m))
        worker.start()

    @staticmethod
    def _fmt_stat(val: float | None, suffix: str = "", digits: int = 2) -> str:
        if val is None:
            return "-"
        return f"{val:.{digits}f}{suffix}"

    def _primer3_seq_name(self) -> str:
        if self.spec.records and 0 <= self.spec.target_record_index < len(self.spec.records):
            return self.spec.records[self.spec.target_record_index].name
        return "Template"

    def get_primer_name(self, set_num: int, role: str) -> str:
        """Return the user-entered primer name for `(set_num, role)` or its `<seq8>_P<n>_<F|R|Probe>` default."""
        role_key = "F" if role.upper().startswith("F") else ("R" if role.upper().startswith("R") else "Probe")
        custom = self._primer_custom_names.get((int(set_num), role_key), "").strip()
        if custom:
            return custom
        return default_primer_name(self._primer3_seq_name(), int(set_num), role_key)

    def _on_primer_name_edited(self, role_key: str, text: str) -> None:
        if self._updating_name_fields or self._current_stats_set_num is None:
            return
        set_num = self._current_stats_set_num
        self._primer_custom_names[(set_num, role_key)] = text.strip()
        # Keep the Primer Name column in oligo_stats_table live-synced
        role_label = {"F": "Forward", "R": "Reverse", "Probe": "Probe"}.get(role_key, role_key)
        for r_i in range(self.oligo_stats_table.rowCount()):
            it0 = self.oligo_stats_table.item(r_i, 0)
            if it0 is not None and it0.text() == role_label:
                self.oligo_stats_table.setItem(
                    r_i, 1, QTableWidgetItem(self.get_primer_name(set_num, role_key))
                )
                break

    def _update_primer3_stats_panel(self) -> None:
        if not self._is_primer3:
            return
        stats = self._primer3_stats
        if stats is None:
            self.oligo_stats_table.setRowCount(0)
            self.pair_stats_lbl.setText("No detailed Primer3 statistics available for this run.")
            self.explain_lbl.setVisible(False)
            return

        # Populate Primer3 Explain diagnostics if present
        explain_parts: list[str] = []
        if stats.left_explain:
            explain_parts.append(f"<b>Left:</b> {stats.left_explain}")
        if stats.right_explain:
            explain_parts.append(f"<b>Right:</b> {stats.right_explain}")
        if stats.internal_explain:
            explain_parts.append(f"<b>Probe:</b> {stats.internal_explain}")
        if stats.pair_explain:
            explain_parts.append(f"<b>Pair:</b> {stats.pair_explain}")
        if explain_parts:
            self.explain_lbl.setText("<b>Primer3 Explain:</b> " + " &nbsp;|&nbsp; ".join(explain_parts))
            self.explain_lbl.setVisible(True)
        else:
            self.explain_lbl.setVisible(False)

        if not stats.sets:
            self.oligo_stats_table.setRowCount(0)
            self.pair_stats_lbl.setText(
                "No primer sets returned. Adjust constraints in the Primer3 parameter window and click Design Primers again."
            )
            return

        sel_rows = sorted({idx.row() for idx in self.table.selectedIndexes()})
        row_idx = sel_rows[0] if sel_rows else 0
        if not (0 <= row_idx < len(stats.sets)):
            row_idx = 0
        ss = stats.sets[row_idx]
        th_unit = " °C" if ss.is_thermodynamic else ""

        self._current_stats_set_num = ss.set_num
        self._updating_name_fields = True
        try:
            self.fwd_name_lbl.setVisible(ss.left is not None)
            self.fwd_name_ed.setVisible(ss.left is not None)
            if ss.left is not None:
                self.fwd_name_ed.setText(self.get_primer_name(ss.set_num, "F"))

            self.rev_name_lbl.setVisible(ss.right is not None)
            self.rev_name_ed.setVisible(ss.right is not None)
            if ss.right is not None:
                self.rev_name_ed.setText(self.get_primer_name(ss.set_num, "R"))

            self.probe_name_lbl.setVisible(ss.internal is not None)
            self.probe_name_ed.setVisible(ss.internal is not None)
            if ss.internal is not None:
                self.probe_name_ed.setText(self.get_primer_name(ss.set_num, "Probe"))
        finally:
            self._updating_name_fields = False

        oligos = [o for o in (ss.left, ss.right, ss.internal) if o is not None]
        self.stats_box.setTitle(
            f"Primer Names & {'Triple' if ss.internal is not None else 'Pair'} Statistics — Set #{ss.set_num}"
        )
        self.oligo_stats_table.setRowCount(len(oligos))
        for r_i, ol in enumerate(oligos):
            vals = [
                ol.role,
                self.get_primer_name(ss.set_num, ol.role),
                ol.span,
                str(ol.length) if ol.length else "-",
                self._fmt_stat(ol.tm, "", 2),
                self._fmt_stat(ol.gc_percent, "%", 1),
                self._fmt_stat(ol.penalty, "", 3),
                self._fmt_stat(ol.self_any, th_unit, 2),
                self._fmt_stat(ol.self_end, th_unit, 2),
                self._fmt_stat(ol.hairpin, th_unit, 2),
                self._fmt_stat(ol.end_stability, " kcal/mol", 2),
            ]
            for c_i, txt in enumerate(vals):
                self.oligo_stats_table.setItem(r_i, c_i, QTableWidgetItem(txt))
        self.oligo_stats_table.resizeColumnsToContents()

        combo_title = "Triple (Pair + Probe) Stats" if ss.internal is not None else "Pair Stats"
        items: list[str] = [
            f"<b>Product Size:</b> {ss.product_size} bp" if ss.product_size else "<b>Product Size:</b> -",
            f"<b>Product Tm:</b> {self._fmt_stat(ss.product_tm, ' °C', 1)}",
            f"<b>Pair Penalty:</b> {self._fmt_stat(ss.pair_penalty, '', 3)}",
        ]
        if ss.internal is not None:
            items.append(f"<b>Triple Penalty (Pair+Probe):</b> {self._fmt_stat(ss.triple_penalty, '', 3)}")
        items.append(f"<b>|Fwd - Rev| Tm Diff:</b> {self._fmt_stat(ss.tm_diff, ' °C', 2)}")
        if ss.internal is not None:
            items.append(f"<b>Probe - Avg Primer Tm:</b> {self._fmt_stat(ss.probe_tm_delta, ' °C', 2)}")
        items.append(f"<b>Pair Compl (Any):</b> {self._fmt_stat(ss.compl_any, th_unit, 2)}")
        items.append(f"<b>Pair Compl (3' End):</b> {self._fmt_stat(ss.compl_end, th_unit, 2)}")
        if ss.template_mispriming is not None:
            items.append(f"<b>Template Mispriming:</b> {self._fmt_stat(ss.template_mispriming, th_unit, 2)}")

        self.pair_stats_lbl.setText(f"<b>{combo_title}:</b> " + " &nbsp;|&nbsp; ".join(items))

    def _selected_primer3_set_numbers(self) -> set[int]:
        if self.job_result is None:
            return set()
        rows = sorted({idx.row() for idx in self.table.selectedIndexes()})
        nums: set[int] = set()
        for r in rows:
            if 0 <= r < len(self.job_result.tabular_rows):
                try:
                    nums.add(int(self.job_result.tabular_rows[r][0]))
                except (ValueError, IndexError):
                    pass
        return nums

    def _apply_all_annotations(self, ann_map: dict[str, list[SequenceAnnotation]]) -> None:
        if self.on_apply_annotations is None:
            return
        self.on_apply_annotations(ann_map)
        total = sum(len(v) for v in ann_map.values())
        self.status_lbl.setText(f"Applied {total} annotation(s) to sequence.")

    def _apply_selected_primer3_annotations(self) -> None:
        if self.on_apply_annotations is None or self.job_result is None:
            return
        selected_sets = self._selected_primer3_set_numbers()
        if not selected_sets:
            QMessageBox.information(
                self,
                "No Set Selected",
                "Select one or more primer/probe set rows in the table first.",
            )
            return
        filtered: dict[str, list[SequenceAnnotation]] = {}
        for rec_name, anns in self.job_result.added_annotations.items():
            matched: list[SequenceAnnotation] = []
            for ann in anns:
                m = re.search(r"\[Set#(\d+)\]", ann.notes or "")
                if m and int(m.group(1)) in selected_sets:
                    s_num = int(m.group(1))
                    cloned = ann.clone()
                    if cloned.category == "Probe":
                        p_name = self.get_primer_name(s_num, "Probe")
                    elif cloned.strand == "-":
                        p_name = self.get_primer_name(s_num, "R")
                    else:
                        p_name = self.get_primer_name(s_num, "F")
                    cloned.name = p_name
                    cloned.label = p_name
                    matched.append(cloned)
            if matched:
                filtered[rec_name] = matched
        self.on_apply_annotations(filtered)
        total = sum(len(v) for v in filtered.values())
        self.status_lbl.setText(
            f"Annotated sequence with {total} primer/probe feature(s) from set(s) {sorted(selected_sets)}."
        )

    def _build_primer3_sequence_records(self) -> list[SequenceRecord]:
        if self.job_result is None:
            return []
        selected_sets = self._selected_primer3_set_numbers()
        target_rows = [
            r
            for r in self.job_result.tabular_rows
            if (not selected_sets or int(r[0]) in selected_sets)
        ]
        seq_name = (
            self.spec.records[self.spec.target_record_index].name
            if self.spec.records
            else "Template"
        )
        out_recs: list[SequenceRecord] = []
        for row in target_rows:
            set_num = row[0]
            fwd_raw = str(row[2] or "").replace("[", "").replace("]", "").strip()
            rev_raw = str(row[6] or "").replace("[", "").replace("]", "").strip()
            probe_raw = str(row[10] or "").replace("[", "").replace("]", "").strip()
            if fwd_raw and fwd_raw != "-":
                out_recs.append(
                    SequenceRecord.from_str(
                        self.get_primer_name(int(set_num), "F"),
                        fwd_raw,
                        description=f"Primer3 Set {set_num} Forward primer (Tm={row[3]}C)",
                    )
                )
            if rev_raw and rev_raw != "-":
                out_recs.append(
                    SequenceRecord.from_str(
                        self.get_primer_name(int(set_num), "R"),
                        rev_raw,
                        description=f"Primer3 Set {set_num} Reverse primer (Tm={row[7]}C)",
                    )
                )
            if probe_raw and probe_raw != "-":
                out_recs.append(
                    SequenceRecord.from_str(
                        self.get_primer_name(int(set_num), "Probe"),
                        probe_raw,
                        description=f"Primer3 Set {set_num} Probe (Tm={row[11]}C, GC={row[12]})",
                    )
                )
        return out_recs

    def _export_primer3_to_alignment(self) -> None:
        recs = self._build_primer3_sequence_records()
        if not recs:
            QMessageBox.information(self, "No Oligos", "No primer or probe sequences available to add.")
            return
        if self.on_append_records is not None:
            self.on_append_records(recs)
            self.status_lbl.setText(f"Added {len(recs)} primer/probe sequence(s) to alignment.")
        elif self.on_open_new_records is not None:
            self.on_open_new_records(recs, "Primer3 Oligos")
            self.status_lbl.setText(f"Opened {len(recs)} primer/probe sequence(s) in new window.")

    def _export_table(self) -> None:
        if self.job_result is None:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export Results Table", "results.tsv", "TSV (*.tsv);;CSV (*.csv)")
        if not path:
            return
        delim = "," if path.lower().endswith(".csv") else "	"
        with open(path, "w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter=delim)
            if self._is_primer3:
                writer.writerow(list(self.job_result.columns) + ["Fwd Name", "Rev Name", "Probe Name"])
                for row in self.job_result.tabular_rows:
                    sn = int(row[0])
                    f_nm = self.get_primer_name(sn, "F") if str(row[2] or "-") != "-" else "-"
                    r_nm = self.get_primer_name(sn, "R") if str(row[6] or "-") != "-" else "-"
                    p_nm = self.get_primer_name(sn, "Probe") if str(row[10] or "-") != "-" else "-"
                    writer.writerow(list(row) + [f_nm, r_nm, p_nm])
            else:
                writer.writerow(self.job_result.columns)
                for row in self.job_result.tabular_rows:
                    writer.writerow(row)
        self.status_lbl.setText(f"Exported results to {path}")
