"""PySide6 QMainWindow shell for PyBioEdit with QtAwesome toolbar icons and native HiDPI."""

from __future__ import annotations

import os
import sys

from PySide6.QtCore import QSize, Qt
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QApplication,
    QComboBox,
    QFileDialog,
    QMainWindow,
    QMessageBox,
    QToolBar,
)

from ..config.keybindings import DEFAULT_KEYBINDINGS, tk_shortcut_to_portable
from ..config.preferences import UserPreferences, load_preferences
from ..controllers import AlignmentController
from ..io.registry import read_sequence_file, write_sequence_file
from ..io.trace_io import load_chromatogram_file
from ..models import SequenceRecord
from .alignment_canvas import QtAlignmentCanvas
from .icons import get_qicon


def _demo_records() -> list[SequenceRecord]:
    return [
        SequenceRecord.from_str("Demo_Seq_1", "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"),
        SequenceRecord.from_str("Demo_Seq_2", "ATGGCCATTGTAATGGGCCGCTGAAAGG-TGCCCGATAG"),
        SequenceRecord.from_str("Demo_Seq_3", "ATGGCCATTGTAATGGGCTGCTGAAAGGGTGCCCGATAG"),
    ]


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
        self.controller = AlignmentController(records=records if records is not None else _demo_records())

        self.canvas = QtAlignmentCanvas(self.controller, self.preferences, parent=self)
        self.setCentralWidget(self.canvas)
        self.canvas.status_changed.connect(self.statusBar().showMessage)

        self._actions: dict[str, QAction] = {}
        self._build_actions()
        self._build_menus()
        self._build_toolbar()

        self.resize(1120, 680)
        self._update_title()
        self.statusBar().showMessage("PyBioEdit (PySide6) ready")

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
        act = QAction(get_qicon(key), label, self)
        act.triggered.connect(slot)
        if shortcut_id:
            act.setShortcut(self._shortcut(shortcut_id))
        self._actions[key] = act
        return act

    def _build_actions(self) -> None:
        self._make_action("file.new", "New Alignment", self.new_alignment, "file.new_alignment")
        self._make_action("file.open", "Open...", self.open_file, "file.open")
        self._make_action("file.save", "Save", self.save_file, "file.save")
        self._make_action("edit.undo", "Undo", self.undo, "edit.undo")
        self._make_action("edit.redo", "Redo", self.redo, "edit.redo")
        self._make_action("edit.cut", "Cut Fragment", self.cut_fragment, "edit.cut_fragment")
        self._make_action("edit.copy", "Copy Selected", self.copy_selected, "edit.copy_sequences")
        self._make_action("edit.paste", "Paste", self.paste_clipboard, "edit.paste_sequences")
        self._make_action("view.zoom_in", "Zoom In", lambda: self.canvas.zoom(2))
        self._make_action("view.zoom_out", "Zoom Out", lambda: self.canvas.zoom(-2))
        self._make_action("seq.edit", "Edit Selected Sequence...", self.open_sequence_editor, "seq.edit_sequence")
        self._make_action("seq.map", "Plasmid / Feature Map...", self.open_plasmid_map, "seq.plasmid_map")
        self._make_action("tool.trace", "Open Sanger Trace (.ab1/.scf)...", self.open_trace_file)
        self._make_action("app.preferences", "Preferences...", self.open_preferences, "edit.preferences")
        self._make_action("tool.blast", "NCBI Online BLAST...", lambda: self.run_tool_dialog("ncbi_blast", "NCBI Online BLAST"))
        self._make_action("tool.ucsc", "UCSC Genome Browser...", lambda: self.run_tool_dialog("ucsc_api", "UCSC Genome Browser"))
        self._make_action("tool.contig", "Contig Assembly (OLC)...", self.open_contig_assembler)

    def _build_menus(self) -> None:
        mb = self.menuBar()
        file_m = mb.addMenu("&File")
        file_m.addAction(self._actions["file.new"])
        file_m.addAction(self._actions["file.open"])
        file_m.addAction(self._actions["file.save"])
        file_m.addSeparator()
        file_m.addAction("Quit", self.close)

        edit_m = mb.addMenu("&Edit")
        edit_m.addAction(self._actions["edit.undo"])
        edit_m.addAction(self._actions["edit.redo"])
        edit_m.addSeparator()
        edit_m.addAction(self._actions["edit.cut"])
        edit_m.addAction(self._actions["edit.copy"])
        edit_m.addAction(self._actions["edit.paste"])
        edit_m.addSeparator()
        edit_m.addAction(self._actions["app.preferences"])

        seq_m = mb.addMenu("&Sequence")
        seq_m.addAction(self._actions["seq.edit"])
        seq_m.addAction(self._actions["seq.map"])
        seq_m.addSeparator()
        seq_m.addAction(self._actions["tool.trace"])

        tools_m = mb.addMenu("&Tools")
        tools_m.addAction(self._actions["tool.blast"])
        tools_m.addAction(self._actions["tool.ucsc"])
        tools_m.addSeparator()
        tools_m.addAction(self._actions["tool.contig"])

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
            None,
            "edit.undo",
            "edit.redo",
            "edit.cut",
            "edit.copy",
            "edit.paste",
            None,
            "seq.edit",
            "seq.map",
            "tool.trace",
            "tool.blast",
            "tool.ucsc",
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
        self.type_combo = QComboBox(tb)
        self.type_combo.addItems(["DNA", "AA"])
        self.type_combo.currentTextChanged.connect(self._on_seq_type_changed)
        tb.addWidget(self.type_combo)

        self.shade_combo = QComboBox(tb)
        self.shade_combo.addItems(["Color", "Identity", "Dots"])
        self.shade_combo.setCurrentText(self.preferences.default_shade_mode)
        self.shade_combo.currentTextChanged.connect(self._on_shade_changed)
        tb.addWidget(self.shade_combo)

    def _on_seq_type_changed(self, value: str) -> None:
        self.canvas.seq_type = value
        self.canvas.viewport().update()

    def _on_shade_changed(self, value: str) -> None:
        self.canvas.shade_mode = value
        self.canvas.viewport().update()

    def _update_title(self) -> None:
        name = os.path.basename(self.current_file) if self.current_file else "Untitled"
        self.setWindowTitle(f"PyBioEdit (Qt) — {name}")

    def new_alignment(self) -> None:
        self.controller = AlignmentController(records=[])
        self.canvas.controller = self.controller
        self.current_file = None
        self._update_title()
        self.canvas._sync_scrollbars()
        self.canvas.viewport().update()

    def open_file(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open Sequence / Alignment File",
            "",
            "Sequence Files (*.fa *.fasta *.fas *.aln *.gb *.gbk *.embl *.dna *.fastq *.sto *.nex);;All Files (*)",
        )
        if not path:
            return
        try:
            recs = read_sequence_file(path)
        except Exception as exc:
            QMessageBox.critical(self, "Open Error", str(exc))
            return
        self.controller = AlignmentController(records=recs)
        self.canvas.controller = self.controller
        self.current_file = path
        self._update_title()
        self.canvas._sync_scrollbars()
        self.canvas.viewport().update()
        self.statusBar().showMessage(f"Loaded {len(recs)} sequence(s) from {os.path.basename(path)}")

    def save_file(self) -> None:
        path = self.current_file
        if not path:
            path, _ = QFileDialog.getSaveFileName(
                self,
                "Save Alignment / Sequence",
                "alignment.fasta",
                "FASTA (*.fasta *.fa);;GenBank (*.gb);;Clustal (*.aln);;All Files (*)",
            )
        if not path:
            return
        try:
            write_sequence_file(path, self.controller.records)
            self.current_file = path
            self._update_title()
            self.statusBar().showMessage(f"Saved to {os.path.basename(path)}")
        except Exception as exc:
            QMessageBox.critical(self, "Save Error", str(exc))

    def undo(self) -> None:
        if self.controller.undo():
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()

    def redo(self) -> None:
        if self.controller.redo():
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()

    def cut_fragment(self) -> None:
        txt = self.controller.cut_fragment_text()
        if txt:
            QApplication.clipboard().setText(txt)
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()

    def copy_selected(self) -> None:
        fasta = self.controller.copy_selected_fasta()
        if fasta:
            QApplication.clipboard().setText(fasta)
            self.statusBar().showMessage("Copied selected sequence(s) to clipboard")

    def paste_clipboard(self) -> None:
        raw = QApplication.clipboard().text()
        if not raw:
            return
        if raw.lstrip().startswith(">"):
            added = self.controller.paste_fasta_records(raw)
            if added:
                self.statusBar().showMessage(f"Pasted {added} sequence(s)")
        else:
            self.controller.paste_fragment_text(raw, overwrite=(self.canvas.edit_mode == "overwrite"))
        self.canvas._sync_scrollbars()
        self.canvas.viewport().update()


    def open_sequence_editor(self) -> None:
        if not self.controller.records:
            return
        idx = max(0, min(self.controller.cursor_row, len(self.controller.records) - 1))
        from .seq_editor_window import QtSequenceEditorWindow

        def _apply(updated_rec: SequenceRecord) -> None:
            self.controller.push_undo()
            self.controller.records[idx] = updated_rec
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()

        win = QtSequenceEditorWindow(
            self.controller.records[idx],
            preferences=self.preferences,
            on_apply=_apply,
            parent=self,
        )
        win.show()
        self._child_windows = getattr(self, "_child_windows", [])
        self._child_windows.append(win)

    def open_plasmid_map(self) -> None:
        if not self.controller.records:
            return
        idx = max(0, min(self.controller.cursor_row, len(self.controller.records) - 1))
        from .plasmid_map_window import QtPlasmidMapWindow

        win = QtPlasmidMapWindow(self.controller.records[idx], parent=self)
        win.show()
        self._child_windows = getattr(self, "_child_windows", [])
        self._child_windows.append(win)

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
        from .trace_window import QtChromatogramWindow

        def _append(rec: SequenceRecord) -> None:
            self.controller.push_undo()
            self.controller.records.append(rec)
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()

        win = QtChromatogramWindow(chrom, on_send_to_alignment=_append, parent=self)
        win.show()
        self._child_windows = getattr(self, "_child_windows", [])
        self._child_windows.append(win)

    def open_preferences(self) -> None:
        from .preferences_dialog import QtPreferencesDialog

        def _apply(prefs: UserPreferences) -> None:
            self.preferences = prefs
            self.canvas.set_preferences(prefs)
            self.statusBar().showMessage(f"Preferences applied (Theme: {prefs.ui_theme})")

        dlg = QtPreferencesDialog(self.preferences, on_apply=_apply, parent=self)
        dlg.exec()

    def open_contig_assembler(self) -> None:
        from .contig_dialog import QtContigAssemblyDialog

        def _open_new(recs: list[SequenceRecord], title: str) -> None:
            win = QtMainWindow(records=recs, current_file=title, preferences=self.preferences)
            win.show()
            self._child_windows = getattr(self, "_child_windows", [])
            self._child_windows.append(win)

        dlg = QtContigAssemblyDialog(
            initial_reads=self.controller.records,
            on_open_contig=_open_new,
            parent=self,
        )
        dlg.show()
        self._child_windows = getattr(self, "_child_windows", [])
        self._child_windows.append(dlg)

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
            win = QtMainWindow(records=recs, current_file=win_title, preferences=self.preferences)
            win.show()
            self._child_windows = getattr(self, "_child_windows", [])
            self._child_windows.append(win)

        def _append(recs: list[SequenceRecord]) -> None:
            self.controller.push_undo()
            self.controller.records.extend(r.clone() for r in recs)
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()

        runner = QtToolJobRunnerDialog(
            plugin=plugin,
            spec=param_dlg.result_spec,
            preferences=self.preferences,
            on_apply_annotations=_apply_anns,
            on_open_new_records=_open_new,
            on_append_records=_append,
            parent=self,
        )
        runner.show()
        self._child_windows = getattr(self, "_child_windows", [])
        self._child_windows.append(runner)

def launch_qt_app(files: list[str] | None = None) -> int:
    """Create the QApplication with HiDPI PassThrough rounding and open QtMainWindow(s)."""
    QApplication.setHighDpiScaleFactorRoundingPolicy(
        Qt.HighDpiScaleFactorRoundingPolicy.PassThrough
    )
    app = QApplication.instance() or QApplication(sys.argv)
    prefs = load_preferences()

    windows: list[QtMainWindow] = []
    for path in files or []:
        if os.path.isfile(path):
            recs = read_sequence_file(path)
            if recs:
                win = QtMainWindow(records=recs, current_file=path, preferences=prefs)
                win.show()
                windows.append(win)

    if not windows:
        win = QtMainWindow(preferences=prefs)
        win.show()
        windows.append(win)

    return int(app.exec())
