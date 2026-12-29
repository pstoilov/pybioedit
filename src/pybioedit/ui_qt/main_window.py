"""PySide6 QMainWindow shell for PyBioEdit with QtAwesome toolbar icons and full alignment parity."""

from __future__ import annotations

import os
import sys

from PySide6.QtCore import QEvent, QObject, QPoint, QRectF, QSize, Qt, QThread, QUrl, Signal
from PySide6.QtGui import QAction, QColor, QKeySequence, QPainter, QPen
from PySide6.QtWidgets import (
    QApplication,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QInputDialog,
    QLabel,
    QMainWindow,
    QMenu,
    QMessageBox,
    QToolBar,
    QVBoxLayout,
    QWidget,
)

from .. import __version__
from ..config.keybindings import DEFAULT_KEYBINDINGS, tk_shortcut_to_portable
from ..config.preferences import UserPreferences, load_preferences, save_preferences
from ..config.themes import AA_COLOR_SCHEMES, NUC_COLOR_SCHEMES
from ..connector_qt import ConnectorBridge
from ..controllers import AlignmentController
from ..io.alignment_io import render_alignment_svg
from pathlib import Path
import re
from ..io.registry import (
    detect_file_format,
    format_supports_annotations,
    read_sequence_file,
    write_sequence_file,
)
from ..io.trace_io import build_demo_chromatogram, load_chromatogram_file
from ..models import SequenceRecord
from ..models.analysis import compute_shannon_entropy, infer_sequence_type
from ..tools.aligners import find_aligner_executable, run_cli_aligner
from .alignment_canvas import QtAlignmentCanvas
from .entropy_dialog import QtEntropyPlotDialog, _EntropyPlotWidget
from .icons import apply_qt_theme_palette, get_app_icon, get_qicon


def _demo_records() -> list[SequenceRecord]:
    return [
        SequenceRecord.from_str("Demo_Seq_1", "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"),
        SequenceRecord.from_str("Demo_Seq_2", "ATGGCCATTGTAATGGGCCGCTGAAAGG-TGCCCGATAG"),
        SequenceRecord.from_str("Demo_Seq_3", "ATGGCCATTGTAATGGGCTGCTGAAAGGGTGCCCGATAG"),
    ]


class _AlignerWorker(QThread):
    finished_ok = Signal()
    failed = Signal(str)

    def __init__(
        self,
        tool_name: str,
        records: list[SequenceRecord],
        configured_path: str = "",
        muscle_options=None,
        parent=None,
    ):
        super().__init__(parent)
        self.tool_name = tool_name
        self.records = [r.clone() for r in records]
        self.configured_path = configured_path
        self.muscle_options = muscle_options
        self.aligned_records: list[SequenceRecord] = []

    def run(self) -> None:
        try:
            exe = find_aligner_executable(
                self.tool_name, configured_path=self.configured_path
            )
            if not exe:
                raise FileNotFoundError(
                    f"Could not locate '{self.tool_name}' executable. "
                    "Configure its path in Edit -> Preferences -> External Tools & APIs."
                )
            self.aligned_records = run_cli_aligner(
                self.records, exe, muscle_options=self.muscle_options
            )
            self.finished_ok.emit()
        except Exception as exc:
            self.failed.emit(str(exc))


class QtMainWindow(QMainWindow):
    """Primary PySide6 alignment editor window powered by AlignmentController."""

    def __init__(
        self,
        records: list[SequenceRecord] | None = None,
        current_file: str | None = None,
        preferences: UserPreferences | None = None,
    ):
        super().__init__()
        self.preferences = preferences or load_preferences()
        self.current_file = current_file
        self.controller = AlignmentController(records=list(records) if records is not None else [])
        self._child_windows: list[QWidget] = []

        self.canvas = QtAlignmentCanvas(self.controller, self.preferences, parent=self)
        self.setCentralWidget(self.canvas)
        self.canvas.status_changed.connect(self.statusBar().showMessage)
        self.canvas.context_menu_requested.connect(self._show_sequence_context_menu)
        self.canvas.sequence_renamed.connect(self._on_sequence_renamed)
        self.canvas.edit_mode_changed.connect(self._sync_edit_mode_combo)

        self._actions: dict[str, QAction] = {}
        self._menu_icon_actions: list[tuple[str, QAction]] = []
        self._shortcut_actions: dict[str, QAction] = {}
        self._last_find_query: str = ""
        self._find_dialog = None
        self._build_actions()
        self._build_menus()
        self._build_toolbar()
        self._apply_detected_seq_type(self.controller.records)

        self.resize(1180, 700)
        self._update_title()
        self.setAcceptDrops(True)
        if self.current_file and os.path.isfile(self.current_file):
            self._record_recent_file(self.current_file)
        self.statusBar().showMessage("PyBioEdit (PySide6) ready")

    def _track_child_window(self, win: QWidget) -> None:
        """Keep a reference to an independent top-level tool window until it is destroyed."""
        self._child_windows.append(win)
        win.destroyed.connect(
            lambda _obj=None, _w=win: self._child_windows.remove(_w) if _w in self._child_windows else None
        )

    def _shortcut(self, action_id: str) -> QKeySequence:
        tk_seq = self.preferences.keybindings.get(action_id, DEFAULT_KEYBINDINGS.get(action_id, ""))
        return QKeySequence(tk_shortcut_to_portable(tk_seq)) if tk_seq else QKeySequence()

    def _make_action(
        self,
        key: str,
        label: str,
        slot,
        shortcut_id: str | None = None,
    ) -> QAction:
        act = QAction(get_qicon(key, theme_name=self.preferences.ui_theme), label, self)
        act.triggered.connect(slot)
        if shortcut_id:
            act.setShortcut(self._shortcut(shortcut_id))
            self._shortcut_actions[shortcut_id] = act
        self._actions[key] = act
        return act

    def _add_menu_action(
        self,
        menu: QMenu,
        label: str,
        slot,
        shortcut_id: str | None = None,
        icon_key: str | None = None,
    ) -> QAction:
        if icon_key:
            act = menu.addAction(get_qicon(icon_key, theme_name=self.preferences.ui_theme), label, slot)
            self._menu_icon_actions.append((icon_key, act))
        else:
            act = menu.addAction(label, slot)
        if shortcut_id:
            act.setShortcut(self._shortcut(shortcut_id))
            self._shortcut_actions[shortcut_id] = act
        return act

    def _refresh_shortcuts(self) -> None:
        for act_id, act in self._shortcut_actions.items():
            act.setShortcut(self._shortcut(act_id))

    def _build_actions(self) -> None:
        self._make_action("file.new", "New Empty Alignment (New Window)", self.new_alignment_window, "file.new_alignment")
        self._make_action("file.open", "Open Alignment / Sequence...", self.open_file, "file.open")
        self._make_action("file.save", "Save", self.save_file, "file.save")
        self._make_action("file.export", "Export Publication SVG...", self.export_alignment_svg, "file.export_svg")

        self._make_action("edit.undo", "Undo", self.undo, "edit.undo")
        self._make_action("edit.redo", "Redo", self.redo, "edit.redo")
        self._make_action("edit.cut", "Cut Fragment", self.cut_fragment, "edit.cut_fragment")
        self._make_action("edit.copy_frag", "Copy Fragment", self.copy_fragment, "edit.copy_fragment")
        self._make_action("edit.paste_frag", "Paste Fragment", self.paste_fragment_clipboard, "edit.paste_fragment")
        self._make_action("edit.cut_seq", "Cut Entire Sequence(s)", self.cut_selected_sequences, "edit.cut_sequences")
        self._make_action("edit.copy", "Copy Entire Sequence(s)", self.copy_selected, "edit.copy_sequences")
        self._make_action("edit.paste", "Paste Entire Sequence(s)", self.paste_sequences_clipboard, "edit.paste_sequences")
        self._make_action("edit.find", "Find...", lambda _checked=False: self.open_find_dialog(), "edit.find")
        self._make_action("edit.delete", "Delete Selected Sequence(s)", self.delete_selected_sequences, "edit.delete_sequences")
        self._make_action("edit.lock", "Toggle Lock Selected", self.toggle_lock_selected, "edit.toggle_lock")
        self._make_action("edit.degap", "Degap Selected Sequence(s)", self.degap_selected_sequences, "edit.degap_sequences")
        self._make_action("app.preferences", "Preferences...", self.open_preferences, "edit.preferences")

        self._make_action("seq.revcomp", "Reverse Complement (Selected)", lambda: self.transform_selected("revcomp"), "seq.revcomp_selected")
        self._make_action("seq.reverse", "Reverse (Selected)", lambda: self.transform_selected("reverse"), "seq.reverse_selected")
        self._make_action("seq.toggle_trans", "Toggle Translation (Selected)", self.toggle_selected_translation, "seq.toggle_translation")

        self._make_action("seq.edit", "Edit Selected Sequence...", self.open_sequence_editor, "seq.edit_sequence")
        self._make_action("seq.map", "Plasmid / Feature Map...", self.open_plasmid_map, "seq.plasmid_map")
        self._make_action("seq.primers", "Design PCR Primers (Primer3)...", self.open_primer3_dialog, "tool.primer3")
        self._make_action("tool.trace", "Open Sanger Trace (.ab1/.scf)...", self.open_trace_file, "tool.trace")
        self._make_action("tool.contig", "Contig Assembly (OLC)...", self.open_contig_assembler, "tool.contig")
        self._make_action("view.zoom_in", "Zoom In", lambda: self.canvas.zoom(2), "view.zoom_in")
        self._make_action("view.zoom_out", "Zoom Out", lambda: self.canvas.zoom(-2), "view.zoom_out")

    def _build_menus(self) -> None:
        mb = self.menuBar()

        file_m = mb.addMenu("&File")
        file_m.addAction(self._actions["file.new"])
        file_m.addAction(self._actions["file.open"])
        self.recent_files_menu = file_m.addMenu("Open &Recent")
        self._rebuild_recent_files_menu()
        self._add_menu_action(file_m, "Import Sequences into Current Window...", self.import_sequences, "file.import_sequences")
        file_m.addSeparator()
        file_m.addAction(self._actions["tool.trace"])
        file_m.addSeparator()
        file_m.addAction(self._actions["file.save"])
        self._add_menu_action(file_m, "Save As...", self.save_file_as, "file.save_as", icon_key="file.save")
        file_m.addAction(self._actions["file.export"])
        self._add_menu_action(file_m, "Export Sequence Graphic (SVG/PDF/PNG)...", self.open_sequence_print_export, "file.export_graphic", icon_key="file.export")
        self._add_menu_action(file_m, "Export Alignment Graphic (SVG/PDF/PNG)...", self.open_alignment_print_export, "file.export_alignment_graphic", icon_key="file.export")
        file_m.addSeparator()
        self._add_menu_action(file_m, "Close Window", self.close, "file.close_window")

        edit_m = mb.addMenu("&Edit")
        edit_m.addAction(self._actions["edit.undo"])
        edit_m.addAction(self._actions["edit.redo"])
        edit_m.addSeparator()
        edit_m.addAction(self._actions["edit.cut"])
        edit_m.addAction(self._actions["edit.copy_frag"])
        edit_m.addAction(self._actions["edit.paste_frag"])
        edit_m.addSeparator()
        edit_m.addAction(self._actions["edit.cut_seq"])
        edit_m.addAction(self._actions["edit.copy"])
        edit_m.addAction(self._actions["edit.paste"])
        edit_m.addSeparator()
        edit_m.addAction(self._actions["edit.find"])
        self._add_menu_action(edit_m, "Select All Sequences", self.select_all_sequences, "edit.select_all")
        self._add_menu_action(edit_m, "Select to Beginning", self.canvas.select_to_beginning, "edit.select_to_beginning")
        self._add_menu_action(edit_m, "Select to End", self.canvas.select_to_end, "edit.select_to_end")
        edit_m.addSeparator()
        self._add_menu_action(edit_m, "Insert Gap at Cursor", self.insert_gap_at_cursor, "edit.insert_gap")
        edit_m.addAction(self._actions["edit.degap"])
        self._add_menu_action(edit_m, "Strip All-Gap Columns", self.strip_all_gap_columns, "edit.strip_all_gap_columns")
        self._add_menu_action(edit_m, "Pad All Sequences to Equal Length", self.pad_all_sequences, "edit.pad_all_sequences")
        edit_m.addSeparator()
        edit_m.addAction(self._actions["edit.lock"])
        self._add_menu_action(edit_m, "Rename Selected Sequence...", self.rename_selected_sequence, "edit.rename_sequence")
        edit_m.addAction(self._actions["edit.delete"])
        edit_m.addSeparator()
        edit_m.addAction(self._actions["app.preferences"])

        seq_m = mb.addMenu("&Sequence")
        self._add_menu_action(seq_m, "New Sequence...", self.new_sequence, "seq.new_sequence", icon_key="file.new")
        seq_m.addAction(self._actions["seq.edit"])
        seq_m.addAction(self._actions["seq.map"])
        self._add_menu_action(seq_m, "Export Sequence Graphic (SVG/PDF/PNG)...", self.open_sequence_print_export, icon_key="file.export")
        self._add_menu_action(seq_m, "Toggle Linear / Circular Topology", self.toggle_selected_topology, "seq.toggle_topology")
        self._add_menu_action(seq_m, "Sorted Six Frame Translation...", self.open_six_frame_translation, "seq.six_frame")
        self._add_menu_action(seq_m, "Extract Spliced Transcripts...", lambda: self.open_transcript_extractor("transcripts"), "seq.extract_transcripts", icon_key="seq.features")
        self._add_menu_action(seq_m, "Extract Exons from Transcripts...", lambda: self.open_transcript_extractor("exons"), "seq.extract_exons", icon_key="seq.features")
        self._add_menu_action(seq_m, "Set Selected as Reference Row", self.set_selected_as_reference, "seq.set_reference_row")
        self._add_menu_action(seq_m, "Set Consensus as Reference Row", self.set_consensus_as_reference, "seq.set_consensus_reference")
        seq_m.addSeparator()
        seq_m.addAction(self._actions["seq.revcomp"])
        self._add_menu_action(seq_m, "Reverse Complement (All)", self.reverse_complement_all, "seq.revcomp_all", icon_key="seq.revcomp")
        self._add_menu_action(seq_m, "Complement (Selected)", lambda: self.transform_selected("complement"), "seq.complement_selected")
        seq_m.addAction(self._actions["seq.reverse"])
        self._add_menu_action(seq_m, "DNA -> RNA (T to U)", lambda: self.dna_rna_convert(to_rna=True), "seq.dna_to_rna")
        self._add_menu_action(seq_m, "RNA -> DNA (U to T)", lambda: self.dna_rna_convert(to_rna=False), "seq.rna_to_dna")
        seq_m.addSeparator()
        seq_m.addAction(self._actions["seq.toggle_trans"])
        self._add_menu_action(seq_m, "Translate Alignment (Frame 1)", lambda: self.translate_alignment(0), "seq.translate_frame1")
        self._add_menu_action(seq_m, "Translate Alignment (Frame 2)", lambda: self.translate_alignment(1), "seq.translate_frame2")
        self._add_menu_action(seq_m, "Translate Alignment (Frame 3)", lambda: self.translate_alignment(2), "seq.translate_frame3")
        seq_m.addSeparator()
        self._add_menu_action(seq_m, "Sort by Sequence Name", self.sort_by_name, "seq.sort_by_name")
        self._add_menu_action(seq_m, "Sort by Residue at Cursor Column", self.sort_by_cursor_col, "seq.sort_by_cursor_col")

        tools_m = mb.addMenu("&Tools")
        self._add_menu_action(tools_m, "Align with MUSCLE v5...", self.open_muscle_dialog, "tool.muscle")
        self._add_menu_action(tools_m, "Align with MAFFT (User-Installed)...", lambda: self.run_local_aligner("mafft"), "tool.mafft")
        tools_m.addSeparator()
        self._add_menu_action(tools_m, "Positional Entropy (Hx) Plot...", self.open_entropy_plot, "tool.entropy_plot")
        tools_m.addSeparator()
        self._add_menu_action(tools_m, "Local BLAST+ Search (User-Installed)...", lambda: self.run_tool_dialog("blastn", "Local BLAST+ Search"), "tool.local_blast", icon_key="tool.blast")
        tools_m.addAction(self._actions["seq.primers"])
        self._add_menu_action(tools_m, "Virtual PCR & Gel Simulation...", self.open_virtual_pcr, "tool.virtual_pcr", icon_key="seq.primers")
        self._add_menu_action(tools_m, "Site-Specific Recombination (Cre / Flp / Dre / VCre)...", self.open_recombination_window, "tool.recombination", icon_key="seq.revcomp")
        tools_m.addSeparator()
        tools_m.addAction(self._actions["tool.contig"])
        tools_m.addSeparator()
        self._add_menu_action(tools_m, "Restriction Digest & Gel Simulation...", self.open_restriction_digest, "tool.restriction_digest", icon_key="tool.digest")
        self._add_menu_action(tools_m, "Compare Sequences by Restriction Digest...", self.open_digest_comparison, "tool.digest_comparison", icon_key="tool.digest")
        tools_m.addSeparator()
        self._add_menu_action(tools_m, "RNA Secondary Structure (ViennaRNA)...", self.open_viennarna_dialog, "tool.viennarna", icon_key="tool.viennarna")

        view_m = mb.addMenu("&View")
        view_m.addAction(self._actions["view.zoom_in"])
        view_m.addAction(self._actions["view.zoom_out"])

    def _build_toolbar(self) -> None:
        tb = QToolBar("Main Toolbar", self)
        tb.setIconSize(QSize(18, 18))
        tb.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonIconOnly)
        self.addToolBar(tb)

        for key in (
            "file.new",
            "file.open",
            "file.save",
            "file.export",
            None,
            "edit.undo",
            "edit.redo",
            "edit.cut",
            "edit.copy",
            "edit.paste",
            "edit.lock",
            None,
            "seq.edit",
            "seq.map",
            "seq.primers",
            "tool.trace",
            "tool.contig",
            None,
            "view.zoom_in",
            "view.zoom_out",
        ):
            if key is None:
                tb.addSeparator()
            else:
                tb.addAction(self._actions[key])

        tb.addSeparator()
        self.edit_mode_combo = QComboBox(tb)
        self.edit_mode_combo.addItems(["Insert", "Overwrite"])
        self.edit_mode_combo.currentTextChanged.connect(self._on_edit_mode_changed)
        tb.addWidget(self.edit_mode_combo)

        self.tool_mode_combo = QComboBox(tb)
        self.tool_mode_combo.addItems(["Edit", "Slide"])
        self.tool_mode_combo.currentTextChanged.connect(self._on_tool_mode_changed)
        tb.addWidget(self.tool_mode_combo)

        self.type_combo = QComboBox(tb)
        self.type_combo.addItems(["DNA", "AA"])
        self.type_combo.currentTextChanged.connect(self._on_seq_type_changed)
        tb.addWidget(self.type_combo)

        self.shade_combo = QComboBox(tb)
        self.shade_combo.addItems(["Color", "Identity", "Conservation", "Dots"])
        self.shade_combo.setCurrentText(self.preferences.default_shade_mode)
        self.shade_combo.currentTextChanged.connect(self._on_shade_changed)
        tb.addWidget(self.shade_combo)

        self.color_scheme_combo = QComboBox(tb)
        self.color_scheme_combo.setToolTip("Residue color scheme (filtered by DNA / AA sequence type)")
        self.color_scheme_combo.currentTextChanged.connect(self._on_color_scheme_changed)
        tb.addWidget(self.color_scheme_combo)

        self.thresh_spin = QDoubleSpinBox(tb)
        self.thresh_spin.setRange(0.30, 1.00)
        self.thresh_spin.setSingleStep(0.05)
        self.thresh_spin.setValue(self.preferences.consensus_threshold)
        self.thresh_spin.setToolTip("Consensus identity threshold for Identity / Dots shading")
        self.thresh_spin.valueChanged.connect(self._on_thresh_changed)
        tb.addWidget(self.thresh_spin)

    def _on_edit_mode_changed(self, val: str) -> None:
        self.canvas.set_edit_mode(val.lower())

    def _sync_edit_mode_combo(self, mode: str) -> None:
        if hasattr(self, 'edit_mode_combo'):
            self.edit_mode_combo.blockSignals(True)
            self.edit_mode_combo.setCurrentText('Overwrite' if mode == 'overwrite' else 'Insert')
            self.edit_mode_combo.blockSignals(False)

    def _on_tool_mode_changed(self, val: str) -> None:
        self.canvas.tool_mode = val.lower()

    def _populate_color_scheme_combo(self) -> None:
        if not hasattr(self, "color_scheme_combo"):
            return
        is_aa = (self.canvas.seq_type or "DNA").upper() in ("AA", "PROTEIN")
        schemes = list(AA_COLOR_SCHEMES.keys()) if is_aa else list(NUC_COLOR_SCHEMES.keys())
        current = (
            self.preferences.aa_scheme
            if is_aa
            else self.preferences.nuc_scheme
        )
        self.color_scheme_combo.blockSignals(True)
        self.color_scheme_combo.clear()
        self.color_scheme_combo.addItems(schemes)
        if current in schemes:
            self.color_scheme_combo.setCurrentText(current)
        self.color_scheme_combo.blockSignals(False)

    def _on_color_scheme_changed(self, scheme_name: str) -> None:
        if not scheme_name:
            return
        is_aa = (self.canvas.seq_type or "DNA").upper() in ("AA", "PROTEIN")
        if is_aa and scheme_name in AA_COLOR_SCHEMES:
            self.preferences.aa_scheme = scheme_name
        elif (not is_aa) and scheme_name in NUC_COLOR_SCHEMES:
            self.preferences.nuc_scheme = scheme_name
        self.canvas.set_preferences(self.preferences)
        self.canvas.viewport().update()

    def _apply_detected_seq_type(self, records: list[SequenceRecord]) -> None:
        detected = infer_sequence_type(records)
        self.canvas.seq_type = detected
        if hasattr(self, "type_combo"):
            self.type_combo.blockSignals(True)
            self.type_combo.setCurrentText(detected)
            self.type_combo.blockSignals(False)
        self._populate_color_scheme_combo()

    def _on_seq_type_changed(self, value: str) -> None:
        self.canvas.seq_type = value
        self._populate_color_scheme_combo()
        self.canvas.viewport().update()

    def _on_shade_changed(self, value: str) -> None:
        self.canvas.shade_mode = value
        self.canvas.viewport().update()

    def _on_thresh_changed(self, value: float) -> None:
        self.canvas.consensus_threshold = float(value)
        self.canvas.viewport().update()

    def _update_title(self) -> None:
        name = os.path.basename(self.current_file) if self.current_file else "Untitled"
        dirty = " *" if getattr(self.controller, "is_dirty", False) else ""
        self.setWindowTitle(f"PyBioEdit (Qt) — {name}{dirty}")

    def _on_sequence_renamed(self, _row: int, new_name: str) -> None:
        self._update_title()
        self.statusBar().showMessage(f"Renamed sequence to: {new_name}")

    def refresh_icons(self) -> None:
        for key, act in self._actions.items():
            act.setIcon(get_qicon(key, theme_name=self.preferences.ui_theme))
        for key, act in self._menu_icon_actions:
            act.setIcon(get_qicon(key, theme_name=self.preferences.ui_theme))
        for w in list(self._child_windows):
            if hasattr(w, "refresh_icons"):
                try:
                    w.refresh_icons(self.preferences)
                except TypeError:
                    w.refresh_icons()

    def _refresh_canvas(self) -> None:
        self.canvas._sync_scrollbars()
        self.canvas.viewport().update()
        self._update_title()

    @staticmethod
    def _mime_has_file_uris(md) -> bool:
        """Return True if QMimeData advertises file URLs or Wayland `text/uri-list`."""
        if md is None:
            return False
        if md.hasUrls():
            return True
        if md.hasFormat("text/uri-list") or md.hasFormat("application/x-kde4-urilist"):
            return True
        return False

    @staticmethod
    def _extract_local_paths_from_mime(md) -> list[str]:
        """Extract local file paths from QMimeData, with fallback to raw `text/uri-list` for Wayland."""
        if md is None:
            return []
        paths: list[str] = []
        if md.hasUrls():
            for u in md.urls():
                if u.isLocalFile():
                    p = u.toLocalFile()
                    if p and p not in paths:
                        paths.append(p)
        if not paths and md.hasFormat("text/uri-list"):
            raw = bytes(md.data("text/uri-list")).decode("utf-8", errors="replace")
            for line in raw.splitlines():
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                u = QUrl(s)
                p = u.toLocalFile() if u.isLocalFile() else (s if os.path.isfile(s) else "")
                if p and p not in paths:
                    paths.append(p)
        if not paths and md.hasText():
            for line in (md.text() or "").splitlines():
                s = line.strip()
                if s.startswith("file://"):
                    p = QUrl(s).toLocalFile()
                    if p and p not in paths:
                        paths.append(p)
        return paths

    def dragEnterEvent(self, event) -> None:
        if self._mime_has_file_uris(event.mimeData()):
            event.acceptProposedAction()
            return
        event.ignore()

    def dragMoveEvent(self, event) -> None:
        if self._mime_has_file_uris(event.mimeData()):
            event.acceptProposedAction()
            return
        event.ignore()

    def dropEvent(self, event) -> None:
        paths = self._extract_local_paths_from_mime(event.mimeData())
        if not paths:
            event.ignore()
            return
        self._handle_dropped_paths(paths)
        event.acceptProposedAction()

    def _handle_dropped_paths(self, paths: list[str]) -> None:
        """Append dropped sequence files to this window (or open Sanger trace files in Trace Viewer)."""
        trace_exts = {".ab1", ".abi", ".scf"}
        appended_records: list[SequenceRecord] = []
        opened_traces = 0
        errors: list[str] = []

        for path in paths:
            if not os.path.isfile(path):
                continue
            ext = Path(path).suffix.lower()
            if ext in trace_exts:
                try:
                    chrom = load_chromatogram_file(path)
                    self._open_chrom_window(chrom)
                    opened_traces += 1
                except Exception as exc:
                    errors.append(f"{os.path.basename(path)}: {exc}")
            else:
                try:
                    recs = read_sequence_file(path)
                    if recs:
                        appended_records.extend(recs)
                        if hasattr(self, "_record_recent_file"):
                            self._record_recent_file(path)
                except Exception as exc:
                    errors.append(f"{os.path.basename(path)}: {exc}")

        if appended_records:
            was_empty = len(self.controller.records) == 0
            self.controller.push_undo()
            self.controller.records.extend(appended_records)
            if was_empty:
                self._apply_detected_seq_type(self.controller.records)
            self._refresh_canvas()

        parts: list[str] = []
        if appended_records:
            parts.append(f"Appended {len(appended_records)} sequence(s)")
        if opened_traces:
            parts.append(f"Opened {opened_traces} trace file(s)")
        if parts:
            self.statusBar().showMessage("; ".join(parts))
        if errors:
            QMessageBox.warning(self, "Drop Error", "\n".join(errors))

    def closeEvent(self, event) -> None:
        if getattr(self.controller, "is_dirty", False):
            doc_name = os.path.basename(self.current_file) if self.current_file else "Untitled"
            reply = QMessageBox.warning(
                self,
                "Unsaved Changes",
                f"'{doc_name}' has unsaved changes. Save before closing?",
                QMessageBox.StandardButton.Save
                | QMessageBox.StandardButton.Ignore
                | QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Save,
            )
            if reply == QMessageBox.StandardButton.Save:
                if self.save_file():
                    event.accept()
                else:
                    event.ignore()
            elif reply == QMessageBox.StandardButton.Ignore:
                event.accept()
            else:
                event.ignore()
            return
        super().closeEvent(event)

    def _target_rows(self) -> list[int]:
        if self.controller.selected_rows:
            return sorted(r for r in self.controller.selected_rows if 0 <= r < len(self.controller.records))
        if 0 <= self.controller.cursor_row < len(self.controller.records):
            return [self.controller.cursor_row]
        return []

    def _show_sequence_context_menu(self, global_pos: QPoint, row: int) -> None:
        if row < 0:
            menu = QMenu(self)
            act_cons = menu.addAction("Set Consensus as Reference Row", self.set_consensus_as_reference)
            act_cons.setCheckable(True)
            act_cons.setChecked(self.controller.reference_row is None)
            menu.exec(global_pos)
            return
        if not (0 <= row < len(self.controller.records)):
            return
        menu = QMenu(self)
        _ic = lambda k: get_qicon(k, theme_name=self.preferences.ui_theme)
        menu.addAction(_ic("seq.edit"), "Edit Sequence...", self.open_sequence_editor)
        menu.addAction(_ic("seq.map"), "Plasmid / Feature Map...", self.open_plasmid_map)
        menu.addSeparator()
        menu.addAction(_ic("edit.copy"), "Copy Sequence(s)", self.copy_selected)
        menu.addAction(_ic("edit.paste"), "Paste Sequence(s)", self.paste_clipboard)
        menu.addAction("Rename Sequence...", self.rename_selected_sequence)
        menu.addAction(_ic("edit.degap"), "Degap Selected Sequence(s)", self.degap_selected_sequences)
        menu.addAction(_ic("edit.lock"), "Toggle Lock", self.toggle_lock_selected)
        menu.addAction(_ic("edit.delete"), "Delete Sequence(s)", self.delete_selected_sequences)
        menu.addSeparator()
        menu.addAction("Set as Reference Row", self.set_selected_as_reference)
        act_cons = menu.addAction("Set Consensus as Reference Row", self.set_consensus_as_reference)
        act_cons.setCheckable(True)
        act_cons.setChecked(self.controller.reference_row is None)
        menu.addAction(_ic("seq.toggle_trans"), "Toggle Translation", self.toggle_selected_translation)
        menu.addAction("Sorted Six Frame Translation...", self.open_six_frame_translation)
        menu.addAction(_ic("seq.features"), "Extract Spliced Transcripts...", lambda: self.open_transcript_extractor("transcripts"))
        menu.addAction(_ic("seq.features"), "Extract Exons from Transcripts...", lambda: self.open_transcript_extractor("exons"))
        menu.addAction(_ic("seq.revcomp"), "Reverse Complement", lambda: self.transform_selected("revcomp"))
        menu.addAction("Complement", lambda: self.transform_selected("complement"))
        menu.addAction(_ic("seq.reverse"), "Reverse", lambda: self.transform_selected("reverse"))
        menu.addSeparator()
        menu.addAction(_ic("seq.primers"), "Design PCR Primers (Primer3)...", self.open_primer3_dialog)
        menu.addAction(_ic("seq.primers"), "Virtual PCR & Gel Simulation...", self.open_virtual_pcr)
        menu.addAction(_ic("seq.revcomp"), "Site-Specific Recombination (Cre / Flp / Dre / VCre)...", self.open_recombination_window)
        menu.addAction(_ic("tool.digest"), "Restriction Digest & Gel Simulation...", self.open_restriction_digest)
        menu.addAction(_ic("tool.viennarna"), "RNA Secondary Structure (ViennaRNA)...", self.open_viennarna_dialog)
        menu.addAction(_ic("file.export"), "Export Sequence Graphic (SVG/PDF/PNG)...", self.open_sequence_print_export)
        menu.exec(global_pos)

    # --- File actions ---
    def _is_empty_window(self) -> bool:
        """Return True if this window is untouched and empty (safe to reuse in place)."""
        return (
            not self.controller.records
            and self.current_file is None
            and not self.controller.undo_stack
            and not getattr(self.controller, "is_dirty", False)
        )

    def open_records_or_reuse(
        self,
        records: list[SequenceRecord],
        current_file: str | None = None,
        status_message: str | None = None,
    ) -> "QtMainWindow":
        """Load `records` in place if this window is empty and untouched; otherwise open a new window."""
        if self._is_empty_window():
            self.controller.records = [r.clone() for r in records]
            self.controller.undo_stack.clear()
            self.controller.redo_stack.clear()
            self.controller.cursor_row = 0
            self.controller.cursor_col = 0
            self.controller.selected_rows = {0} if self.controller.records else set()
            self.controller.block_selection = None
            self.controller.block_drag_anchor = None
            self.controller.reference_row = None
            if hasattr(self.controller, "mark_clean"):
                self.controller.mark_clean()
            self.current_file = current_file
            self._apply_detected_seq_type(self.controller.records)
            self._refresh_canvas()
            if status_message:
                self.statusBar().showMessage(status_message)
            return self

        win = QtMainWindow(records=records, current_file=current_file, preferences=self.preferences)
        win.show()
        self._child_windows.append(win)
        if status_message:
            self.statusBar().showMessage(status_message)
        return win

    def new_alignment_window(self) -> None:
        win = QtMainWindow(records=[], current_file=None, preferences=self.preferences)
        win.show()
        self._child_windows.append(win)

    def _rebuild_recent_files_menu(self) -> None:
        menu = getattr(self, "recent_files_menu", None)
        if menu is None:
            return
        menu.clear()
        recents = list(self.preferences.recent_files)
        if not recents:
            empty_act = menu.addAction("(No Recent Files)")
            empty_act.setEnabled(False)
            return
        for idx, path in enumerate(recents, start=1):
            base = os.path.basename(path) or path
            parent_dir = os.path.dirname(path)
            label = f"&{idx}. {base}" if idx <= 9 else f"{idx}. {base}"
            if parent_dir:
                short_dir = parent_dir if len(parent_dir) <= 44 else f"...{parent_dir[-41:]}"
                label = f"{label}  ({short_dir})"
            act = menu.addAction(label)
            act.setToolTip(path)
            act.setStatusTip(path)
            act.triggered.connect(lambda _checked=False, _p=path: self.open_recent_file(_p))
        menu.addSeparator()
        clear_act = menu.addAction("Clear Recent Files")
        clear_act.triggered.connect(self._clear_recent_files)

    def _sync_recent_menus_all_windows(self) -> None:
        recents = list(self.preferences.recent_files)
        app = QApplication.instance()
        if app is None:
            self._rebuild_recent_files_menu()
            return
        for w in app.topLevelWidgets():
            if isinstance(w, QtMainWindow):
                w.preferences.recent_files = list(recents)
                w._rebuild_recent_files_menu()

    def _record_recent_file(self, path: str | None) -> None:
        if not path or not os.path.isfile(path):
            return
        if self.preferences.add_recent_file(path):
            try:
                save_preferences(self.preferences)
            except Exception:
                pass
            self._sync_recent_menus_all_windows()

    def _clear_recent_files(self) -> None:
        self.preferences.clear_recent_files()
        try:
            save_preferences(self.preferences)
        except Exception:
            pass
        self._sync_recent_menus_all_windows()

    def open_recent_file(self, path: str) -> bool:
        norm = os.path.abspath(os.path.expanduser(str(path or "").strip()))
        if not norm or not os.path.isfile(norm):
            QMessageBox.warning(
                self,
                "Recent File Not Found",
                f"The file no longer exists:\n{norm}\n\nIt will be removed from Recent Files.",
            )
            self.preferences.recent_files = [
                p for p in self.preferences.recent_files if os.path.abspath(os.path.expanduser(p)) != norm
            ]
            try:
                save_preferences(self.preferences)
            except Exception:
                pass
            self._sync_recent_menus_all_windows()
            return False
        try:
            recs = read_sequence_file(norm)
        except Exception as exc:
            QMessageBox.critical(self, "Open Error", str(exc))
            return False
        self._record_recent_file(norm)
        reused = self._is_empty_window()
        msg = (
            f"Opened {len(recs)} sequence(s) from {os.path.basename(norm)}"
            if reused
            else f"Opened {len(recs)} sequence(s) from {os.path.basename(norm)} in new window"
        )
        self.open_records_or_reuse(recs, current_file=norm, status_message=msg)
        return True

    def open_file(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open Sequence / Alignment File",
            "",
            "Sequence Files (*.fa *.fasta *.fas *.fsa *.fna *.faa *.aln *.gb *.gbk *.genbank *.embl *.emb *.dna *.fq *.fastq *.sto *.sth *.nex *.phy);;All Files (*)",
        )
        if not path:
            return False
        try:
            recs = read_sequence_file(path)
        except Exception as exc:
            QMessageBox.critical(self, "Open Error", str(exc))
            return
        self._record_recent_file(path)
        reused = self._is_empty_window()
        msg = (
            f"Opened {len(recs)} sequence(s) from {os.path.basename(path)}"
            if reused
            else f"Opened {len(recs)} sequence(s) from {os.path.basename(path)} in new window"
        )
        self.open_records_or_reuse(recs, current_file=path, status_message=msg)

    def import_sequences(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Import Sequences into Current Window",
            "",
            "Sequence Files (*.fa *.fasta *.fas *.fsa *.fna *.faa *.aln *.gb *.gbk *.genbank *.embl *.emb *.dna *.fq *.fastq *.sto *.sth *.nex *.phy);;All Files (*)",
        )
        if not path:
            return
        try:
            recs = read_sequence_file(path)
        except Exception as exc:
            QMessageBox.critical(self, "Import Error", str(exc))
            return
        if recs:
            was_empty = len(self.controller.records) == 0
            self.controller.push_undo()
            self.controller.records.extend(recs)
            if was_empty:
                self._apply_detected_seq_type(self.controller.records)
            self._refresh_canvas()
            self.statusBar().showMessage(f"Imported {len(recs)} sequence(s)")

    @staticmethod
    def build_save_as_defaults(
        current_file: str | None,
        records: list[SequenceRecord],
    ) -> tuple[str, str, str]:
        """Return `(default_path, filter_string, selected_filter)` for Save As.

        When any sequence has feature annotations, defaults to GenBank (`.gb`) if there is
        no current file (e.g., clipboard/new) or if the current file's format does not
        support annotations (e.g., FASTA, Clustal).
        """
        gb_filter = "GenBank (*.gb *.gbk)"
        dna_filter = "SnapGene (*.dna)"
        embl_filter = "EMBL (*.embl)"
        fasta_filter = "FASTA (*.fasta *.fa)"
        clustal_filter = "Clustal (*.aln)"
        all_filter = "All Files (*)"

        has_annotations = any(bool(r.annotations) for r in records)
        if has_annotations:
            filters = ";;".join([gb_filter, dna_filter, embl_filter, fasta_filter, clustal_filter, all_filter])
            if current_file and format_supports_annotations(current_file):
                fmt = detect_file_format(current_file)
                sel_f = {
                    "genbank": gb_filter,
                    "snapgene": dna_filter,
                    "embl": embl_filter,
                }.get(fmt, gb_filter)
                return current_file, filters, sel_f

            if current_file:
                p = Path(current_file)
                if p.suffix.lower() == ".gz":
                    p = p.with_suffix("")
                default_path = str(p.with_suffix(".gb"))
            elif len(records) == 1 and records[0].name.strip():
                safe_stem = re.sub(r"[^A-Za-z0-9._-]+", "_", records[0].name.strip()).strip("._") or "sequence"
                default_path = f"{safe_stem}.gb"
            else:
                default_path = "alignment.gb"
            return default_path, filters, gb_filter

        filters = ";;".join([fasta_filter, gb_filter, dna_filter, embl_filter, clustal_filter, all_filter])
        default_path = current_file or "alignment.fasta"
        fmt = detect_file_format(default_path)
        sel_f = {
            "fasta": fasta_filter,
            "genbank": gb_filter,
            "snapgene": dna_filter,
            "embl": embl_filter,
            "clustal": clustal_filter,
        }.get(fmt, fasta_filter)
        return default_path, filters, sel_f

    def _confirm_save_path(self, path: str) -> bool:
        """Warn and require confirmation if saving annotated sequence(s) to a format without annotations."""
        fmt = detect_file_format(path)
        if not format_supports_annotations(fmt):
            annotated = [r for r in self.controller.records if r.annotations]
            if annotated:
                total_anns = sum(len(r.annotations) for r in annotated)
                names = ", ".join(r.name for r in annotated[:4])
                if len(annotated) > 4:
                    names += f" (+{len(annotated) - 4} more)"
                fmt_label = fmt.upper()
                reply = QMessageBox.warning(
                    self,
                    "Annotations Will Be Lost",
                    f"You are saving {len(annotated)} annotated sequence(s) ({names}, "
                    f"{total_anns} feature(s) total) in {fmt_label} format.\n\n"
                    f"{fmt_label} files do not store feature annotations, so all annotations "
                    "will be lost in the saved file. Use File -> Save As and choose GenBank (.gb) "
                    "to preserve annotations.\n\n"
                    f"Do you want to continue saving as {fmt_label}?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel,
                    QMessageBox.StandardButton.Cancel,
                )
                return reply == QMessageBox.StandardButton.Yes
        return True

    def save_file(self) -> bool:
        if not self.current_file:
            return self.save_file_as()
        if not self._confirm_save_path(self.current_file):
            self.statusBar().showMessage("Save cancelled — use Save As to choose GenBank (.gb)")
            return False
        try:
            write_sequence_file(self.current_file, self.controller.records)
            self.controller.mark_clean()
            self._update_title()
            self._record_recent_file(self.current_file)
            self.statusBar().showMessage(f"Saved to {os.path.basename(self.current_file)}")
            return True
        except Exception as exc:
            QMessageBox.critical(self, "Save Error", str(exc))
            return False

    def save_file_as(self) -> bool:
        default_path, filters, sel_filter = self.build_save_as_defaults(
            self.current_file, self.controller.records
        )
        path, chosen_filter = QFileDialog.getSaveFileName(
            self,
            "Save Alignment / Sequence As",
            default_path,
            filters,
            sel_filter,
        )
        if not path:
            return
        if not Path(path).suffix:
            ext_map = {
                "GenBank (*.gb *.gbk)": ".gb",
                "SnapGene (*.dna)": ".dna",
                "EMBL (*.embl)": ".embl",
                "FASTA (*.fasta *.fa)": ".fasta",
                "Clustal (*.aln)": ".aln",
            }
            ext = ext_map.get(chosen_filter)
            if ext:
                path = f"{path}{ext}"
        if not self._confirm_save_path(path):
            self.statusBar().showMessage("Save cancelled")
            return False
        self.current_file = path
        try:
            write_sequence_file(self.current_file, self.controller.records)
            self.controller.mark_clean()
            self._update_title()
            self._record_recent_file(self.current_file)
            self.statusBar().showMessage(f"Saved to {os.path.basename(self.current_file)}")
            return True
        except Exception as exc:
            QMessageBox.critical(self, "Save Error", str(exc))
            return False

    def export_alignment_svg(self) -> None:
        if not self.controller.records:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export Publication SVG", "alignment.svg", "SVG (*.svg)")
        if not path:
            return
        try:
            svg = render_alignment_svg(
                self.controller.records,
                seq_type=self.canvas.seq_type,
                shade_mode=self.canvas.shade_mode,
                threshold=self.canvas.consensus_threshold,
            )
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(svg)
            self.statusBar().showMessage(f"Exported SVG to {os.path.basename(path)}")
        except Exception as exc:
            QMessageBox.critical(self, "SVG Export Error", str(exc))

    # --- Edit actions ---
    def undo(self) -> None:
        if self.controller.undo():
            self._refresh_canvas()

    def redo(self) -> None:
        if self.controller.redo():
            self._refresh_canvas()

    def cut_fragment(self) -> None:
        txt = self.controller.cut_fragment_text()
        if txt:
            QApplication.clipboard().setText(txt)
            self._refresh_canvas()

    def copy_fragment(self) -> None:
        txt = self.controller.extract_fragment_text()
        if txt:
            QApplication.clipboard().setText(txt)
            self.statusBar().showMessage("Copied fragment to clipboard")

    def copy_selected(self) -> None:
        fasta = self.controller.copy_selected_fasta()
        if fasta:
            QApplication.clipboard().setText(fasta)
            self.statusBar().showMessage("Copied selected sequence(s) to clipboard")

    def cut_selected_sequences(self) -> None:
        fasta = self.controller.copy_selected_fasta()
        if not fasta:
            return
        QApplication.clipboard().setText(fasta)
        removed = self.controller.delete_selected_sequences()
        if removed:
            self._refresh_canvas()
            self.statusBar().showMessage(f"Cut {removed} sequence(s) to clipboard")
        else:
            self.statusBar().showMessage("Copied selected sequence(s) (locked rows were not deleted)")

    def paste_fragment_clipboard(self) -> None:
        raw = QApplication.clipboard().text()
        if not raw:
            return
        if self.controller.paste_fragment_text(raw, overwrite=(self.canvas.edit_mode == "overwrite")):
            self._refresh_canvas()
            self.statusBar().showMessage("Pasted fragment at cursor")

    def paste_sequences_clipboard(self) -> None:
        raw = QApplication.clipboard().text()
        if not raw:
            return
        added = self.controller.paste_fasta_records(raw)
        if added:
            self._refresh_canvas()
            self.statusBar().showMessage(f"Pasted {added} sequence(s)")

    def paste_clipboard(self) -> None:
        raw = QApplication.clipboard().text()
        if not raw:
            return
        if raw.lstrip().startswith(">"):
            self.paste_sequences_clipboard()
        else:
            self.paste_fragment_clipboard()

    def _selected_query_text(self) -> str:
        """Return currently selected ungapped bases if a single-row block selection is active."""
        blk = self.controller.normalized_block_selection()
        if blk is None:
            return ""
        r0, r1, c0, c1 = blk
        if r0 != r1 or not (0 <= r0 < len(self.controller.records)):
            return ""
        seq = self.controller.records[r0].seq
        frag = "".join(ch for ch in seq[c0 : c1 + 1] if ch not in ("-", ".", " "))
        return frag if len(frag) <= 120 else ""

    def open_find_dialog(self) -> None:
        if not self.controller.records:
            self.statusBar().showMessage("No sequences loaded to search")
            return
        from .find_dialog import QtFindDialog

        if self._find_dialog is None:
            def _on_nav(match, idx: int, total: int) -> None:
                self.controller.cursor_row = match.record_index
                self.controller.cursor_col = match.col_start
                self.controller.selected_rows = {match.record_index}
                self.controller.block_selection = (
                    match.record_index,
                    match.record_index,
                    match.col_start,
                    match.col_end,
                )
                self.canvas.ensure_cell_visible(match.record_index, match.col_start)
                self.canvas.viewport().update()
                self.statusBar().showMessage(
                    f"Match {idx + 1}/{total} ({match.strand} strand) in {match.record_name} "
                    f"at cols {match.col_start + 1}..{match.col_end + 1} "
                    f"(bp {match.ungapped_start}..{match.ungapped_end})"
                )

            self._find_dialog = QtFindDialog(
                get_records=lambda: self.controller.records,
                get_selected_indices=lambda: self._target_rows(),
                get_seq_type=lambda: self.canvas.seq_type,
                on_navigate=_on_nav,
                allow_scope_toggle=True,
                title="PyBioEdit (Qt) — Find in Alignment",
                parent=self,
            )
            self._child_windows.append(self._find_dialog)

        prefill = self._selected_query_text() or self._last_find_query
        self._find_dialog.open_with_query(prefill)

    def find_motif(self, query: str | None = None) -> tuple[int, int, int] | None:
        if not self.controller.records:
            return None
        if not isinstance(query, str) or not query.strip():
            self.open_find_dialog()
            return None
        query = query.strip()
        self._last_find_query = query
        hit = self.controller.find_motif(query)
        if hit is None:
            self.statusBar().showMessage(f"Motif '{query}' not found in alignment")
            return None
        row, c0, c1 = hit
        self.canvas.ensure_cell_visible(row, c0)
        self.canvas.viewport().update()
        rec_name = self.controller.records[row].name
        self.statusBar().showMessage(f"Found '{query}' in {rec_name} at columns {c0 + 1}..{c1 + 1}")
        return hit

    def select_all_sequences(self) -> None:
        self.controller.select_all_sequences()
        self.canvas.viewport().update()

    def insert_gap_at_cursor(self) -> None:
        if self.controller.insert_char("-", overwrite=False):
            self._refresh_canvas()

    def degap_selected_sequences(self) -> None:
        mod_seqs, removed_gaps = self.controller.degap_selected_sequences()
        if removed_gaps > 0:
            self._refresh_canvas()
            self.statusBar().showMessage(
                f"Removed {removed_gaps} gap(s) from {mod_seqs} sequence(s)"
            )
        else:
            self.statusBar().showMessage("No gaps removed (selected sequences have no gaps or are locked)")

    def strip_all_gap_columns(self) -> None:
        recs = self.controller.records
        if not recs:
            return
        max_len = self.controller.max_cols
        keep = [
            c
            for c in range(max_len)
            if any((c < len(r.seq) and r.seq[c] not in ("-", ".", " ")) for r in recs)
        ]
        if len(keep) == max_len:
            return
        self.controller.push_undo()
        for r in recs:
            if not r.locked:
                r.seq = [r.seq[c] if c < len(r.seq) else "-" for c in keep]
        self._refresh_canvas()
        self.statusBar().showMessage(f"Stripped {max_len - len(keep)} all-gap column(s)")

    def pad_all_sequences(self) -> None:
        recs = self.controller.records
        if not recs:
            return
        max_len = self.controller.max_cols
        self.controller.push_undo()
        for r in recs:
            if not r.locked and len(r.seq) < max_len:
                r.seq.extend(["-"] * (max_len - len(r.seq)))
        self._refresh_canvas()
        self.statusBar().showMessage(f"Padded sequences to {max_len} columns")

    def toggle_lock_selected(self) -> None:
        n = self.controller.toggle_lock()
        if n:
            self.canvas.viewport().update()

    def rename_selected_sequence(self) -> None:
        rows = self._target_rows()
        if not rows:
            return
        self.canvas.begin_inline_rename(rows[0])

    def delete_selected_sequences(self) -> None:
        removed = self.controller.delete_selected_sequences()
        if removed:
            self._refresh_canvas()
            self.statusBar().showMessage(f"Deleted {removed} sequence(s)")

    # --- Sequence actions ---
    def new_sequence(self) -> None:
        name, ok = QInputDialog.getText(self, "New Sequence", "Sequence name:", text=f"Seq_{len(self.controller.records) + 1}")
        if not ok or not name.strip():
            return
        seq_str, ok2 = QInputDialog.getText(self, "New Sequence", "Sequence residues:")
        if not ok2:
            return
        self.controller.push_undo()
        self.controller.records.append(SequenceRecord.from_str(name.strip(), seq_str.strip().upper()))
        self._refresh_canvas()

    def toggle_selected_topology(self) -> None:
        rows = self._target_rows()
        if not rows:
            return
        self.controller.push_undo()
        for r in rows:
            if not self.controller.records[r].locked:
                self.controller.records[r].toggle_topology()
        self.canvas.viewport().update()

    def set_selected_as_reference(self) -> None:
        rows = self._target_rows()
        if rows:
            self.controller.reference_row = rows[0]
            rec = self.controller.records[rows[0]]
            self.statusBar().showMessage(f"Reference row set to '{rec.name}'")
            self.canvas.viewport().update()

    def set_consensus_as_reference(self) -> None:
        self.controller.reference_row = None
        self.statusBar().showMessage("Reference row set to Consensus")
        self.canvas.viewport().update()

    def clear_reference_row(self) -> None:
        self.set_consensus_as_reference()

    def transform_selected(self, op: str) -> None:
        rows = self._target_rows()
        if not rows:
            return
        self.controller.push_undo()
        for r in rows:
            rec = self.controller.records[r]
            if rec.locked:
                continue
            if op == "revcomp":
                rec.reverse_complement()
            elif op == "complement":
                rec.complement()
            elif op == "reverse":
                rec.reverse()
        self._refresh_canvas()

    def reverse_complement_all(self) -> None:
        if not self.controller.records:
            return
        self.controller.push_undo()
        for rec in self.controller.records:
            if not rec.locked:
                rec.reverse_complement()
        self._refresh_canvas()

    def dna_rna_convert(self, to_rna: bool) -> None:
        rows = self._target_rows() or list(range(len(self.controller.records)))
        if not rows:
            return
        self.controller.push_undo()
        src_ch, dst_ch = ("T", "U") if to_rna else ("U", "T")
        for r in rows:
            rec = self.controller.records[r]
            if not rec.locked:
                rec.seq = [dst_ch if c.upper() == src_ch else c for c in rec.seq]
        self.canvas.viewport().update()

    def toggle_selected_translation(self) -> None:
        rows = self._target_rows()
        if not rows:
            return
        self.controller.push_undo()
        orig_col = self.controller.cursor_col
        new_cursor_col: int | None = None
        for r in rows:
            rec = self.controller.records[r]
            if not rec.locked:
                mapped_col = rec.toggle_translation(orig_col)
                if r == self.controller.cursor_row or new_cursor_col is None:
                    new_cursor_col = mapped_col
        if new_cursor_col is not None:
            self.controller.cursor_col = new_cursor_col
            self.controller.block_selection = None
            self.controller.block_drag_anchor = None
        self._refresh_canvas()
        if new_cursor_col is not None:
            self.canvas.ensure_cell_visible(self.controller.cursor_row, new_cursor_col)
            self.canvas.viewport().update()

    def translate_alignment(self, frame: int) -> None:
        if not self.controller.records:
            return
        self.controller.push_undo()
        for rec in self.controller.records:
            if not rec.locked:
                rec.translate(frame=frame)
        self.type_combo.setCurrentText("AA")
        self._refresh_canvas()

    def sort_by_name(self) -> None:
        if not self.controller.records:
            return
        self.controller.push_undo()
        self.controller.records.sort(key=lambda r: r.name.lower())
        self.canvas.viewport().update()

    def sort_by_cursor_col(self) -> None:
        if not self.controller.records:
            return
        col = self.controller.cursor_col
        self.controller.push_undo()
        self.controller.records.sort(
            key=lambda r: (r.seq[col].upper() if col < len(r.seq) else "~", r.name.lower())
        )
        self.canvas.viewport().update()

    # --- Secondary windows & tools ---
    def open_sequence_editor(self) -> None:
        if not self.controller.records:
            return
        idx = max(0, min(self.controller.cursor_row, len(self.controller.records) - 1))
        from .seq_editor_window import QtSequenceEditorWindow

        def _apply(updated_rec: SequenceRecord) -> None:
            self.controller.push_undo()
            self.controller.records[idx] = updated_rec
            self._refresh_canvas()

        win = QtSequenceEditorWindow(
            self.controller.records[idx],
            preferences=self.preferences,
            on_apply=_apply,
            seq_type=self.canvas.seq_type,
            owner_window=self,
            parent=None,
        )
        win.show()
        self._track_child_window(win)

    def open_plasmid_map(self) -> None:
        if not self.controller.records:
            return
        idx = max(0, min(self.controller.cursor_row, len(self.controller.records) - 1))
        from .plasmid_map_window import QtPlasmidMapWindow

        win = QtPlasmidMapWindow(
            self.controller.records[idx],
            preferences=self.preferences,
            owner_window=self,
            parent=None,
        )
        win.show()
        self._track_child_window(win)

    def open_trace_file(self, path: str | None = None) -> None:
        if not path:
            path, _ = QFileDialog.getOpenFileName(
                self, "Open Sanger Chromatogram", "", "Chromatograms (*.ab1 *.abi *.scf);;All Files (*)"
            )
        if not path:
            return
        try:
            chrom = load_chromatogram_file(path)
        except Exception as exc:
            QMessageBox.critical(self, "Chromatogram Error", str(exc))
            return
        self._open_chrom_window(chrom)

    def open_demo_trace(self) -> None:
        self._open_chrom_window(build_demo_chromatogram())

    def _open_chrom_window(self, chrom) -> None:
        from .trace_window import QtChromatogramWindow

        def _append(rec: SequenceRecord) -> None:
            self.controller.push_undo()
            self.controller.records.append(rec)
            self._refresh_canvas()

        win = QtChromatogramWindow(
            chrom,
            on_send_to_alignment=_append,
            reference_records=self.controller.records,
            preferences=self.preferences,
            parent=None,
        )
        win.show()
        self._track_child_window(win)

    def open_six_frame_translation(self) -> None:
        if not self.controller.records:
            return
        idx = max(0, min(self.controller.cursor_row, len(self.controller.records) - 1))
        rec = self.controller.records[idx]
        from .six_frame_window import QtSixFrameOptionsDialog, QtSortedSixFrameWindow

        opt_dlg = QtSixFrameOptionsDialog(rec.name, parent=self)
        if opt_dlg.exec() != QtSixFrameOptionsDialog.DialogCode.Accepted or opt_dlg.result_options is None:
            return
        mode, custom, min_nt = opt_dlg.result_options

        def _open_new(recs: list[SequenceRecord], title: str) -> None:
            self.open_records_or_reuse(recs, current_file=title)

        def _annotate(anns) -> None:
            self.controller.push_undo()
            self.controller.records[idx].annotations.extend(anns)
            self.canvas.viewport().update()

        win = QtSortedSixFrameWindow(
            rec,
            initiation_mode=mode,
            custom_start_codon=custom,
            min_nt_length=min_nt,
            on_open_new_records=_open_new,
            on_annotate_record=_annotate,
            parent=None,
        )
        win.show()
        self._track_child_window(win)

    def open_transcript_extractor(self, mode: str = "transcripts") -> None:
        if not self.controller.records:
            QMessageBox.information(
                self,
                "Extract Exons" if mode == "exons" else "Extract Spliced Transcripts",
                "Open or create a sequence first.",
            )
            return
        idx = max(0, min(self.controller.cursor_row, len(self.controller.records) - 1))
        rec = self.controller.records[idx]
        from .transcript_extract_dialog import prompt_and_extract_transcripts_or_exons

        res = prompt_and_extract_transcripts_or_exons(
            rec,
            mode="exons" if mode == "exons" else "transcripts",
            allow_append_current=True,
            parent=self,
        )
        if res is None:
            return
        extracted, target = res
        kind = "exon" if mode == "exons" else "spliced transcript"
        if target == "append":
            self.controller.push_undo()
            self.controller.records.extend(r.clone() for r in extracted)
            self._refresh_canvas()
            self.statusBar().showMessage(
                f"Appended {len(extracted)} {kind}(s) extracted from {rec.name}"
            )
        else:
            title = f"{rec.name}_{'exons' if mode == 'exons' else 'transcripts'}"
            self.open_records_or_reuse(
                extracted,
                current_file=title,
                status_message=f"Extracted {len(extracted)} {kind}(s) from {rec.name}",
            )

    def open_viennarna_dialog(self) -> None:
        if not self.controller.records:
            QMessageBox.information(self, "ViennaRNA", "Open or create a nucleotide sequence first.")
            return
        from .rna_fold_dialog import QtViennaRnaDialog

        def _annotate(rec_idx: int, anns: list[SequenceAnnotation]) -> None:
            if 0 <= rec_idx < len(self.controller.records) and anns:
                self.controller.push_undo()
                self.controller.records[rec_idx].annotations.extend(anns)
                self._refresh_canvas()
                self.statusBar().showMessage(
                    f"Added {len(anns)} ViennaRNA stem annotation(s) to {self.controller.records[rec_idx].name}"
                )

        dlg = QtViennaRnaDialog(
            records=self.controller.records,
            selected_rows=set(self.controller.selected_rows),
            preferences=self.preferences,
            on_annotate_record=_annotate,
            on_open_preferences=self.open_preferences,
            parent=None,
        )
        dlg.show()
        self._track_child_window(dlg)

    def open_entropy_plot(self) -> None:
        if not self.controller.records:
            return
        dlg = QtEntropyPlotDialog(self.controller.records, preferences=self.preferences, parent=None)
        dlg.show()
        self._track_child_window(dlg)

    def open_muscle_dialog(self) -> None:
        if len(self.controller.records) < 2:
            QMessageBox.information(self, "MUSCLE v5", "Need at least 2 sequences to align.")
            return
        from .aligner_dialog import QtMuscleAlignDialog

        cfg_path = self.preferences.get_tool_path("muscle")
        exe = find_aligner_executable("muscle", configured_path=cfg_path)
        dlg = QtMuscleAlignDialog(len(self.controller.records), executable_path=exe, parent=self)
        if dlg.exec() == QtMuscleAlignDialog.DialogCode.Accepted and dlg.result_options is not None:
            self.run_local_aligner("muscle", muscle_options=dlg.result_options)

    def run_local_aligner(self, tool_name: str, muscle_options=None) -> None:
        if len(self.controller.records) < 2:
            QMessageBox.information(self, "Aligner", "Need at least 2 sequences to align.")
            return
        cfg_path = self.preferences.get_tool_path(tool_name)
        self.statusBar().showMessage(f"Running {tool_name}...")
        worker = _AlignerWorker(
            tool_name,
            self.controller.records,
            configured_path=cfg_path,
            muscle_options=muscle_options,
            parent=self,
        )
        self._aligner_worker = worker

        def _done() -> None:
            if worker.aligned_records:
                reused = self._is_empty_window()
                msg = (
                    f"{tool_name} alignment loaded."
                    if reused
                    else f"{tool_name} alignment opened in new window."
                )
                self.open_records_or_reuse(
                    worker.aligned_records,
                    current_file=f"{tool_name}_alignment",
                    status_message=msg,
                )

        worker.finished_ok.connect(_done)
        worker.failed.connect(lambda msg: QMessageBox.critical(self, f"{tool_name} Error", msg))
        worker.start()

    def open_alignment_print_export(self) -> None:
        if not self.controller.records:
            return
        from .alignment_print_window import QtAlignmentPrintExportWindow

        dlg = QtAlignmentPrintExportWindow(
            records=self.controller.records,
            seq_type=self.canvas.seq_type,
            shade_mode=self.canvas.shade_mode,
            consensus_threshold=self.canvas.consensus_threshold,
            reference_row=self.controller.reference_row,
            preferences=self.preferences,
            selected_indices=self._target_rows(),
            parent=None,
        )
        dlg.show()
        self._track_child_window(dlg)

    def open_sequence_print_export(self) -> None:
        if not self.controller.records:
            return
        idx = max(0, min(self.controller.cursor_row, len(self.controller.records) - 1))
        from .sequence_print_window import QtSequencePrintExportWindow

        dlg = QtSequencePrintExportWindow(self.controller.records[idx], preferences=self.preferences, parent=None)
        dlg.show()
        self._track_child_window(dlg)

    def open_primer3_dialog(self) -> None:
        if not self.controller.records:
            return
        from ..tools import create_default_tool_registry
        from .primer3_dialog import QtPrimer3Dialog
        from .tool_dialogs import QtToolJobRunnerDialog

        reg = create_default_tool_registry()
        plugin = reg.get("primer3_core")
        if plugin is None:
            QMessageBox.warning(self, "Tool Unavailable", "Primer3 tool plugin is not registered.")
            return

        def _apply_anns(ann_map: dict) -> None:
            self.controller.push_undo()
            for rec in self.controller.records:
                if rec.name in ann_map:
                    rec.annotations.extend(a.clone() for a in ann_map[rec.name])
            self.canvas.viewport().update()

        def _open_new(recs: list[SequenceRecord], win_title: str) -> None:
            self.open_records_or_reuse(recs, current_file=win_title)

        def _append(recs: list[SequenceRecord]) -> None:
            self.controller.push_undo()
            self.controller.records.extend(r.clone() for r in recs)
            self._refresh_canvas()

        def _run_primer3_job(spec) -> None:
            runner = QtToolJobRunnerDialog(
                plugin=plugin,
                spec=spec,
                preferences=self.preferences,
                on_apply_annotations=_apply_anns,
                on_open_new_records=_open_new,
                on_append_records=_append,
                parent=None,
            )
            runner.show()
            self._track_child_window(runner)

        dlg = QtPrimer3Dialog(
            records=self.controller.records,
            default_record_index=self.controller.cursor_row,
            preferences=self.preferences,
            on_design=_run_primer3_job,
            parent=None,
        )
        dlg.show()
        self._track_child_window(dlg)

    def open_preferences(self) -> None:
        from .preferences_dialog import QtPreferencesDialog

        def _apply(prefs: UserPreferences) -> None:
            self.preferences = prefs
            apply_qt_theme_palette(QApplication.instance(), prefs.ui_theme)
            self.refresh_icons()
            self._refresh_shortcuts()
            self.canvas.set_preferences(prefs)
            self.shade_combo.setCurrentText(prefs.default_shade_mode)
            self.thresh_spin.setValue(prefs.consensus_threshold)
            self.statusBar().showMessage(f"Preferences applied (Theme: {prefs.ui_theme})")

        dlg = QtPreferencesDialog(self.preferences, on_apply=_apply, parent=self)
        dlg.exec()

    def _collect_all_open_window_records(self) -> list[SequenceRecord]:
        """Collect deduplicated SequenceRecords across all open QtMainWindow instances."""
        merged: list[SequenceRecord] = []
        seen: set[tuple[str, str]] = set()
        windows: list[QtMainWindow] = [self]
        app = QApplication.instance()
        if app is not None:
            for w in app.topLevelWidgets():
                if isinstance(w, QtMainWindow) and w is not self:
                    windows.append(w)
        for win in windows:
            for rec in win.controller.records:
                sig = (rec.name, rec.ungapped_sequence_str)
                if sig not in seen:
                    seen.add(sig)
                    merged.append(rec)
        return merged

    def open_virtual_pcr(self) -> None:
        from .pcr_window import QtVirtualPcrWindow

        sel_rows = self._target_rows()
        init_idx = sel_rows[0] if sel_rows else 0
        open_recs = self._collect_all_open_window_records()

        def _open_amplicons(recs: list[SequenceRecord], title: str | None) -> None:
            self.open_records_or_reuse(recs, current_file=title)

        win = QtVirtualPcrWindow(
            records=self.controller.records,
            open_window_records=open_recs,
            initial_record_idx=init_idx,
            on_open_records=_open_amplicons,
            preferences=self.preferences,
            parent=None,
        )
        win.show()
        self._track_child_window(win)

    def open_recombination_window(self) -> None:
        if not self.controller.records:
            QMessageBox.information(
                self,
                "Site-Specific Recombination",
                "Open or create a nucleotide sequence first.",
            )
            return
        from .pcr_window import QtVirtualPcrWindow
        from .recombination_dialog import QtRecombinationWindow

        sel_rows = self._target_rows()
        init_idx = sel_rows[0] if sel_rows else 0

        def _open_products(recs: list[SequenceRecord], title: str | None) -> None:
            self.open_records_or_reuse(recs, current_file=title)

        def _append_products(recs: list[SequenceRecord]) -> None:
            self.controller.push_undo()
            self.controller.records.extend(r.clone() for r in recs)
            self._refresh_canvas()

        def _apply_site_anns(rec_idx: int, anns: list) -> None:
            if 0 <= rec_idx < len(self.controller.records):
                self.controller.push_undo()
                self.controller.records[rec_idx].annotations = [a.clone() for a in anns]
                self.canvas.viewport().update()

        def _send_to_pcr(alleles: list[SequenceRecord]) -> None:
            open_recs = list(alleles)
            seen = {(r.name, r.ungapped_sequence_str) for r in open_recs}
            for r in self._collect_all_open_window_records():
                sig = (r.name, r.ungapped_sequence_str)
                if sig not in seen:
                    seen.add(sig)
                    open_recs.append(r)
            pcr_win = QtVirtualPcrWindow(
                records=alleles,
                open_window_records=open_recs,
                initial_record_idx=0,
                on_open_records=_open_products,
                preferences=self.preferences,
                parent=None,
            )
            if len(alleles) >= 2:
                pcr_win.set_workflow_mode("genotyping")
            pcr_win.show()
            self._track_child_window(pcr_win)

        win = QtRecombinationWindow(
            records=self.controller.records,
            initial_record_idx=init_idx,
            on_open_records=_open_products,
            on_append_records=_append_products,
            on_apply_site_annotations=_apply_site_anns,
            on_send_to_pcr=_send_to_pcr,
            preferences=self.preferences,
            parent=None,
        )
        win.show()
        self._track_child_window(win)

    def open_restriction_digest(self) -> None:
        if not self.controller.records:
            return
        from .digest_window import QtRestrictionDigestWindow

        sel_rows = self._target_rows() or [0]
        win = QtRestrictionDigestWindow(
            self.controller.records,
            initial_selected_indices=sel_rows,
            preferences=self.preferences,
            parent=None,
        )
        win.show()
        self._track_child_window(win)

    def open_digest_comparison(self) -> None:
        if len(self.controller.records) < 2:
            QMessageBox.information(
                self,
                "Compare by Restriction Digest",
                "Need at least 2 sequences in the alignment to compare restriction digests.",
            )
            return
        from .digest_compare_window import QtDigestCompareWindow

        sel_rows = self._target_rows()
        idx_a = sel_rows[0] if len(sel_rows) >= 1 else 0
        idx_b = sel_rows[1] if len(sel_rows) >= 2 else (1 if idx_a == 0 else 0)
        win = QtDigestCompareWindow(
            self.controller.records,
            initial_idx_a=idx_a,
            initial_idx_b=idx_b,
            preferences=self.preferences,
            parent=None,
        )
        win.show()
        self._track_child_window(win)

    def open_contig_assembler(self) -> None:
        from .contig_dialog import QtContigAssemblyDialog

        def _open_new(recs: list[SequenceRecord], title: str) -> None:
            self.open_records_or_reuse(recs, current_file=title)

        dlg = QtContigAssemblyDialog(
            initial_reads=self.controller.records,
            on_open_contig=_open_new,
            parent=None,
        )
        dlg.show()
        self._track_child_window(dlg)

    def run_tool_dialog(self, tool_id: str, title: str) -> None:
        from ..tools import create_default_tool_registry
        from .tool_dialogs import QtToolJobRunnerDialog, QtToolParameterDialog

        reg = create_default_tool_registry()
        plugin = reg.get(tool_id)
        if plugin is None:
            QMessageBox.warning(self, "Tool Unavailable", f"Tool '{tool_id}' is not registered.")
            return

        param_dlg = QtToolParameterDialog(
            tool_id=tool_id,
            title=title,
            records=self.controller.records,
            default_record_index=self.controller.cursor_row,
            parent=self,
        )
        if param_dlg.exec() != QtToolParameterDialog.DialogCode.Accepted or param_dlg.result_spec is None:
            return

        def _apply_anns(ann_map: dict) -> None:
            self.controller.push_undo()
            for rec in self.controller.records:
                if rec.name in ann_map:
                    rec.annotations.extend(a.clone() for a in ann_map[rec.name])
            self.canvas.viewport().update()

        def _open_new(recs: list[SequenceRecord], win_title: str) -> None:
            self.open_records_or_reuse(recs, current_file=win_title)

        def _append(recs: list[SequenceRecord]) -> None:
            self.controller.push_undo()
            self.controller.records.extend(r.clone() for r in recs)
            self._refresh_canvas()

        runner = QtToolJobRunnerDialog(
            plugin=plugin,
            spec=param_dlg.result_spec,
            preferences=self.preferences,
            on_apply_annotations=_apply_anns,
            on_open_new_records=_open_new,
            on_append_records=_append,
            parent=None,
        )
        runner.show()
        self._track_child_window(runner)

    def get_selection_for_connector(self, doc_id: str | None = None) -> dict:
        """Return active sequence/block selection and open documents for the browser connector."""
        return build_connector_selection_payload([self], active_window=self, doc_id=doc_id)

    def _launch_tool_runner(
        self,
        plugin,
        spec,
        title_override: str | None = None,
    ):
        from .tool_dialogs import QtToolJobRunnerDialog

        def _apply_anns(ann_map: dict) -> None:
            self.controller.push_undo()
            for rec in self.controller.records:
                if rec.name in ann_map:
                    rec.annotations.extend(a.clone() for a in ann_map[rec.name])
            self.canvas.viewport().update()

        def _open_new(recs: list[SequenceRecord], win_title: str) -> None:
            self.open_records_or_reuse(recs, current_file=win_title)

        def _append(recs: list[SequenceRecord]) -> None:
            self.controller.push_undo()
            self.controller.records.extend(r.clone() for r in recs)
            self._refresh_canvas()

        runner = QtToolJobRunnerDialog(
            plugin=plugin,
            spec=spec,
            preferences=self.preferences,
            on_apply_annotations=_apply_anns,
            on_open_new_records=_open_new,
            on_append_records=_append,
            parent=None,
        )
        if title_override:
            runner.setWindowTitle(f"PyBioEdit — {title_override}")
        runner.show()
        self._track_child_window(runner)
        return runner

    def handle_browser_import(self, data: dict, job_id: str) -> None:
        """Handle an incoming browser extension import payload on the Qt GUI thread."""
        from ..connector_imports import build_import_job_spec
        from ..tools import create_default_tool_registry

        source = str(data.get("source") or "unknown")
        self._last_connector_import = (data, job_id)

        try:
            tool_id, spec, display_label = build_import_job_spec(
                data, records=self.controller.records
            )
        except ValueError as exc:
            self.statusBar().showMessage(f"Browser import error ({source}): {exc}", 6000)
            return

        reg = create_default_tool_registry()
        plugin = reg.get(tool_id)
        if plugin is None:
            self.statusBar().showMessage(
                f"Browser import unavailable: tool '{tool_id}' is not registered.", 6000
            )
            return

        self.statusBar().showMessage(f"Starting {display_label} ({job_id})...", 5000)
        self._launch_tool_runner(plugin, spec, title_override=display_label)


def _connector_record_molecule(rec: SequenceRecord, canvas_seq_type: str | None = None) -> str:
    """Return ``"protein"`` or ``"dna"`` for a record exposed to the browser connector."""
    if rec.is_toggled_protein:
        return "protein"
    if (canvas_seq_type or "").strip().upper() in ("AA", "PROTEIN"):
        return "protein"
    if infer_sequence_type([rec]) == "AA":
        return "protein"
    return "dna"


def build_connector_selection_payload(
    windows: list[QtMainWindow],
    active_window: QtMainWindow | None = None,
    doc_id: str | None = None,
) -> dict:
    """Build the /api/v1/selection JSON payload from open QtMainWindow instances."""
    open_docs: list[dict] = []
    target_win: QtMainWindow | None = None
    explicit_row: int | None = None

    for w_idx, win in enumerate(windows):
        win_seq_type = getattr(getattr(win, "canvas", None), "seq_type", None)
        for r_idx, rec in enumerate(win.controller.records):
            rec_id = f"{w_idx}:{r_idx}"
            molecule = _connector_record_molecule(rec, win_seq_type)
            open_docs.append(
                {
                    "id": rec_id,
                    "name": rec.name,
                    "length": len(rec),
                    "molecule": molecule,
                }
            )
            if doc_id is not None and doc_id == rec_id:
                target_win = win
                explicit_row = r_idx

    if target_win is None:
        target_win = active_window if active_window in windows else (windows[-1] if windows else None)
    if target_win is None or not target_win.controller.records:
        return {
            "active": None,
            "selected": [],
            "count": 0,
            "fasta": "",
            "open_documents": open_docs,
        }

    records = target_win.controller.records
    blk = target_win.controller.normalized_block_selection()

    if explicit_row is not None:
        target_rows = [explicit_row]
    elif blk is not None:
        target_rows = [r for r in range(blk[0], blk[1] + 1) if 0 <= r < len(records)]
    else:
        sel_rows = [r for r in target_win._target_rows() if 0 <= r < len(records)]
        if sel_rows:
            target_rows = sel_rows
        else:
            target_rows = [max(0, min(target_win.controller.cursor_row, len(records) - 1))]

    win_idx = windows.index(target_win) if target_win in windows else 0
    target_seq_type = getattr(getattr(target_win, "canvas", None), "seq_type", None)
    selected_items: list[dict] = []

    for row_idx in target_rows:
        rec = records[row_idx]
        is_sub = False
        seq_range = None
        if explicit_row is None and blk is not None and blk[0] <= row_idx <= blk[1]:
            if blk[2] >= len(rec.seq):
                continue
            raw_slice = "".join(rec.seq[blk[2] : min(len(rec), blk[3] + 1)])
            seq_str = "".join(ch for ch in raw_slice if ch not in ("-", ".", " "))
            is_sub = True
            seq_range = {"start": blk[2] + 1, "end": min(len(rec), blk[3] + 1)}
        else:
            seq_str = "".join(ch for ch in rec.seq if ch not in ("-", ".", " "))

        header = f"{rec.name}:{seq_range['start']}-{seq_range['end']}" if seq_range else rec.name
        selected_items.append(
            {
                "id": f"{win_idx}:{row_idx}",
                "name": rec.name,
                "molecule": _connector_record_molecule(rec, target_seq_type),
                "topology": getattr(rec, "topology", "linear"),
                "is_subselection": is_sub,
                "range": seq_range,
                "sequence": seq_str,
                "fasta": f">{header}\n{seq_str}",
            }
        )

    combined_fasta = "\n".join(item["fasta"] for item in selected_items)
    return {
        "active": selected_items[0] if selected_items else None,
        "selected": selected_items,
        "count": len(selected_items),
        "fasta": combined_fasta,
        "open_documents": open_docs,
    }


def _start_app_connector(
    app: QApplication,
    windows: list[QtMainWindow],
    preferences: UserPreferences | None = None,
) -> ConnectorBridge:
    """Start a single application-wide ConnectorBridge bound to the QApplication lifecycle."""

    def _open_windows() -> list[QtMainWindow]:
        live = [w for w in app.topLevelWidgets() if isinstance(w, QtMainWindow) and w.isVisible()]
        return live if live else list(windows)

    def _active_window() -> QtMainWindow | None:
        act = app.activeWindow()
        if isinstance(act, QtMainWindow):
            return act
        live = _open_windows()
        return live[-1] if live else None

    def _provide_selection(doc_id: str | None) -> dict:
        return build_connector_selection_payload(
            _open_windows(),
            active_window=_active_window(),
            doc_id=doc_id,
        )

    def _on_import(data: dict, job_id: str) -> None:
        win = _active_window()
        if win is None:
            win = QtMainWindow(preferences=preferences or load_preferences())
            win.show()
            windows.append(win)
        win.handle_browser_import(data, job_id)
        win.raise_()
        win.activateWindow()

    def _on_status(_running: bool, message: str) -> None:
        win = _active_window()
        if win is not None:
            win.statusBar().showMessage(message, 4000)

    bridge = ConnectorBridge(
        app_version=__version__,
        selection_provider=_provide_selection,
        parent=app,
    )
    bridge.import_requested.connect(_on_import)
    bridge.status_changed.connect(_on_status)
    app.aboutToQuit.connect(bridge.stop)
    bridge.start()
    return bridge


def _has_installed_desktop_entry(app_id: str) -> bool:
    """Return True if `<app_id>.desktop` exists in standard XDG applications directories."""
    if sys.platform != "linux":
        return False
    xdg_home = Path(os.environ.get("XDG_DATA_HOME") or (Path.home() / ".local" / "share"))
    xdg_dirs = [
        Path(p)
        for p in os.environ.get("XDG_DATA_DIRS", "/usr/local/share:/usr/share").split(":")
        if p
    ]
    filename = f"{app_id}.desktop"
    return any((base / "applications" / filename).is_file() for base in [xdg_home, *xdg_dirs])

def launch_qt_app(files: list[str] | None = None) -> int:
    """Create the QApplication with HiDPI PassThrough rounding and open QtMainWindow(s)."""
    if sys.platform == "win32":
        try:
            import ctypes

            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(
                "org.pybioedit.PyBioEdit"
            )
        except Exception:
            pass
    QApplication.setHighDpiScaleFactorRoundingPolicy(
        Qt.HighDpiScaleFactorRoundingPolicy.PassThrough
    )
    app = QApplication.instance() or QApplication(sys.argv)
    if _has_installed_desktop_entry("pybioedit"):
        app.setDesktopFileName("pybioedit")
    app_icon = get_app_icon()
    if not app_icon.isNull():
        app.setWindowIcon(app_icon)
    prefs = load_preferences()
    apply_qt_theme_palette(app, prefs.ui_theme)

    trace_exts = {".ab1", ".abi", ".scf"}
    trace_paths: list[str] = []
    windows: list[QtMainWindow] = []
    for path in files or []:
        if not os.path.isfile(path):
            continue
        if Path(path).suffix.lower() in trace_exts:
            trace_paths.append(path)
            continue
        recs = read_sequence_file(path)
        if recs:
            win = QtMainWindow(records=recs, current_file=path, preferences=prefs)
            win.show()
            windows.append(win)

    if not windows:
        win = QtMainWindow(preferences=prefs)
        win.show()
        windows.append(win)

    if trace_paths:
        host_win = windows[0]
        for tpath in trace_paths:
            try:
                chrom = load_chromatogram_file(tpath)
                host_win._open_chrom_window(chrom)
            except Exception:
                pass

    class _FileOpenEventFilter(QObject):
        def eventFilter(self, obj: QObject, event: QEvent) -> bool:
            if event.type() == QEvent.Type.FileOpen:
                fpath = event.file()  # type: ignore[attr-defined]
                if fpath and os.path.isfile(fpath):
                    if Path(fpath).suffix.lower() in trace_exts:
                        try:
                            chrom = load_chromatogram_file(fpath)
                            windows[0]._open_chrom_window(chrom)
                        except Exception:
                            pass
                    else:
                        recs = read_sequence_file(fpath)
                        if recs:
                            opened = windows[0].open_records_or_reuse(recs, current_file=fpath)
                            if opened not in windows:
                                windows.append(opened)
                    return True
            return super().eventFilter(obj, event)

    file_open_filter = _FileOpenEventFilter(app)
    app.installEventFilter(file_open_filter)
    app._pybioedit_file_open_filter = file_open_filter  # type: ignore[attr-defined]

    connector = _start_app_connector(app, windows, preferences=prefs)
    app._pybioedit_connector = connector  # type: ignore[attr-defined]

    return int(app.exec())
