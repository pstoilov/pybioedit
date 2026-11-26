"""PySide6 SequenceEditorWindow backed by SequenceEditorController."""

from __future__ import annotations

from typing import Callable

from PySide6.QtCore import QRectF, QSize, Qt, Signal
from PySide6.QtGui import QAction, QColor, QFont, QFontMetricsF, QKeyEvent, QMouseEvent, QPainter, QPen
from PySide6.QtWidgets import (
    QAbstractScrollArea,
    QApplication,
    QInputDialog,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QToolBar,
)

from ..config.preferences import UserPreferences, load_preferences
from ..controllers import SequenceEditorController
from ..models import SequenceRecord
from .icons import get_qicon


class _QtSeqEditorCanvas(QAbstractScrollArea):
    """Wrapped chunk-of-10 sequence & annotation canvas using QPainter."""

    status_changed = Signal(str)
    BLOCK_SIZE = 10

    def __init__(
        self,
        controller: SequenceEditorController,
        preferences: UserPreferences,
        parent=None,
    ):
        super().__init__(parent)
        self.controller = controller
        self.preferences = preferences
        self.font_size = max(9, preferences.font_size)
        self.edit_mode = "insert"
        self.residues_per_line = 60
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self._sync_scrollbars()

    def zoom(self, delta: int) -> None:
        self.font_size = max(7, min(26, self.font_size + delta))
        self._sync_scrollbars()
        self.viewport().update()

    def _metrics(self) -> tuple[QFont, float, float, float]:
        seq_font = QFont(self.preferences.font_family, self.font_size, QFont.Weight.Bold)
        fm = QFontMetricsF(seq_font)
        cw = max(10.0, fm.horizontalAdvance("W") + 4.0)
        ch = max(18.0, fm.height() + 6.0)
        line_h = ch + 26.0
        return seq_font, cw, ch, line_h

    def _sync_scrollbars(self) -> None:
        _f, _cw, _ch, line_h = self._metrics()
        n = len(self.controller.record.seq)
        total_lines = max(1, (n + self.residues_per_line - 1) // self.residues_per_line)
        vis_lines = max(1, int(self.viewport().height() // line_h))
        vbar = self.verticalScrollBar()
        vbar.setRange(0, max(0, total_lines - vis_lines))
        vbar.setPageStep(vis_lines)

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._sync_scrollbars()

    def paintEvent(self, _event) -> None:
        painter = QPainter(self.viewport())
        try:
            painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)
            vw, vh = self.viewport().width(), self.viewport().height()
            white_col = QColor("#ffffff")
            painter.fillRect(0, 0, vw, vh, white_col)

            seq_font, cw, ch, line_h = self._metrics()
            ui_font = QFont()
            ui_font.setPointSize(max(8, min(16, int(round(self.font_size * 0.85)))))

            nuc_palette = self.preferences.resolved_nuc_colors()
            aa_palette = self.preferences.resolved_aa_colors()
            palette = aa_palette if self.controller.record.is_toggled_protein else nuc_palette

            # Pre-cache QColor & QPen objects outside the inner residue loop
            default_pair = (white_col, QPen(QColor("#212121")))
            style_cache: dict[str, tuple[QColor, QPen]] = {
                k.upper(): (QColor(bg), QPen(QColor(fg))) for k, (bg, fg) in palette.items()
            }
            sel_bg = QColor("#bbdefb")
            pos_pen = QPen(QColor("#546e7a"))
            cursor_pen = QPen(QColor("#1565c0"), 2)
            ann_text_pen = QPen(white_col)
            ann_color_cache: dict[str, QColor] = {}

            seq = self.controller.record.seq
            n = len(seq)
            rpl = self.residues_per_line
            scroll_line = self.verticalScrollBar().value()
            vis_lines = int(vh // line_h) + 2
            total_lines = max(1, (n + rpl - 1) // rpl)
            sel = self.controller.normalized_selection()

            left_margin = 68.0
            block_gap = 10.0

            def x_for_offset(off: int) -> float:
                return left_margin + off * cw + (off // self.BLOCK_SIZE) * block_gap

            for line_idx in range(scroll_line, min(total_lines, scroll_line + vis_lines)):
                y_top = 10.0 + (line_idx - scroll_line) * line_h
                start_i = line_idx * rpl
                end_i = min(n, start_i + rpl)

                # Left 1-based position label
                painter.setFont(ui_font)
                painter.setPen(pos_pen)
                painter.drawText(
                    QRectF(4.0, y_top, left_margin - 10.0, ch),
                    Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                    str(start_i + 1),
                )

                # Sequence residues
                painter.setFont(seq_font)
                for idx in range(start_i, end_i):
                    off = idx - start_i
                    x0 = x_for_offset(off)
                    base = seq[idx]
                    bg_col, fg_pen = style_cache.get(base.upper(), default_pair)
                    in_sel = sel is not None and sel[0] <= idx <= sel[1]
                    rect = QRectF(x0, y_top, cw, ch)
                    painter.fillRect(rect, sel_bg if in_sel else bg_col)
                    painter.setPen(fg_pen)
                    painter.drawText(rect, Qt.AlignmentFlag.AlignCenter, base)

                    if idx == self.controller.cursor_pos:
                        painter.setPen(cursor_pen)
                        painter.drawLine(int(x0), int(y_top), int(x0), int(y_top + ch))

                # Feature bars overlapping this line
                bar_y = y_top + ch + 4.0
                for ann in self.controller.record.annotations:
                    a_s = max(start_i, ann.start - 1)
                    a_e = min(end_i - 1, ann.end - 1)
                    if a_e < a_s:
                        continue
                    bx0 = x_for_offset(a_s - start_i)
                    bx1 = x_for_offset(a_e - start_i) + cw
                    bar_rect = QRectF(bx0, bar_y, max(6.0, bx1 - bx0), 12.0)
                    col_key = ann.color or "#1565c0"
                    bar_col = ann_color_cache.get(col_key)
                    if bar_col is None:
                        bar_col = QColor(col_key)
                        ann_color_cache[col_key] = bar_col
                    painter.fillRect(bar_rect, bar_col)
                    painter.setFont(ui_font)
                    painter.setPen(ann_text_pen)
                    painter.drawText(
                        bar_rect.adjusted(3, 0, -2, 0),
                        Qt.AlignmentFlag.AlignVCenter,
                        ann.label,
                    )
        finally:
            painter.end()

    def mousePressEvent(self, event: QMouseEvent) -> None:
        pos = event.position()
        _f, cw, _ch, line_h = self._metrics()
        line_idx = self.verticalScrollBar().value() + max(0, int((pos.y() - 10.0) // line_h))
        left_margin = 68.0
        block_gap = 10.0
        rel_x = max(0.0, pos.x() - left_margin)
        block_px = self.BLOCK_SIZE * cw + block_gap
        blk = int(rel_x // block_px)
        rem = rel_x - blk * block_px
        off = min(self.residues_per_line - 1, blk * self.BLOCK_SIZE + min(self.BLOCK_SIZE - 1, int(rem // cw)))
        idx = max(0, min(len(self.controller.record.seq), line_idx * self.residues_per_line + off))
        self.controller.cursor_pos = idx
        self.controller.selection = None
        self.status_changed.emit(f"Cursor at 1-based position {idx + 1}")
        self.viewport().update()

    def keyPressEvent(self, event: QKeyEvent) -> None:
        key = event.key()
        if key == Qt.Key.Key_Left:
            self.controller.cursor_pos = max(0, self.controller.cursor_pos - 1)
        elif key == Qt.Key.Key_Right:
            self.controller.cursor_pos = min(len(self.controller.record.seq), self.controller.cursor_pos + 1)
        elif key == Qt.Key.Key_Backspace:
            self.controller.delete_selection_or_char(backspace=True)
        elif key == Qt.Key.Key_Delete:
            self.controller.delete_selection_or_char(backspace=False)
        else:
            txt = event.text()
            if txt and len(txt) == 1 and (txt.isalpha() or txt in "-.*"):
                self.controller.insert_text(txt.upper(), overwrite=(self.edit_mode == "overwrite"))
            else:
                super().keyPressEvent(event)
                return
        self._sync_scrollbars()
        self.viewport().update()


class QtSequenceEditorWindow(QMainWindow):
    """PySide6 single-sequence & feature editor window."""

    def __init__(
        self,
        record: SequenceRecord,
        preferences: UserPreferences | None = None,
        on_apply: Callable[[SequenceRecord], None] | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.preferences = preferences or load_preferences()
        self.controller = SequenceEditorController(record)
        self._on_apply = on_apply

        self.canvas = _QtSeqEditorCanvas(self.controller, self.preferences, parent=self)
        self.setCentralWidget(self.canvas)
        self.canvas.status_changed.connect(self.statusBar().showMessage)

        self._build_toolbar()
        self.setWindowTitle(f"PyBioEdit (Qt) — Sequence Editor: {self.controller.record.name}")
        self.resize(960, 620)
        self.statusBar().showMessage(
            f"{self.controller.record.name} ({len(self.controller.record.seq)} residues, "
            f"{len(self.controller.record.annotations)} annotation(s))"
        )

    def _build_toolbar(self) -> None:
        tb = QToolBar("Sequence Editor Toolbar", self)
        tb.setIconSize(QSize(18, 18))
        self.addToolBar(tb)

        apply_act = QAction(get_qicon("file.save"), "Apply & Close", self)
        apply_act.triggered.connect(self.apply_and_close)
        tb.addAction(apply_act)

        tb.addSeparator()
        self.name_edit = QLineEdit(self.controller.record.name, tb)
        self.name_edit.setMaximumWidth(200)
        self.name_edit.textChanged.connect(self._on_name_changed)
        tb.addWidget(self.name_edit)

        tb.addSeparator()
        for key, label, slot in (
            ("edit.undo", "Undo", self._undo),
            ("edit.redo", "Redo", self._redo),
            ("edit.cut", "Cut", self._cut),
            ("edit.copy", "Copy", self._copy),
            ("edit.paste", "Paste", self._paste),
        ):
            act = QAction(get_qicon(key), label, self)
            act.triggered.connect(slot)
            tb.addAction(act)

        tb.addSeparator()
        find_act = QAction(get_qicon("tool.blast"), "Find Motif...", self)
        find_act.triggered.connect(self._find_motif)
        tb.addAction(find_act)

        map_act = QAction(get_qicon("seq.map"), "Plasmid / Feature Map", self)
        map_act.triggered.connect(self._open_plasmid_map)
        tb.addAction(map_act)

        tb.addSeparator()
        zi = QAction(get_qicon("view.zoom_in"), "Zoom In", self)
        zi.triggered.connect(lambda: self.canvas.zoom(2))
        tb.addAction(zi)
        zo = QAction(get_qicon("view.zoom_out"), "Zoom Out", self)
        zo.triggered.connect(lambda: self.canvas.zoom(-2))
        tb.addAction(zo)

    def _on_name_changed(self, text: str) -> None:
        self.controller.record.name = text.strip() or self.controller.record.name

    def _undo(self) -> None:
        if self.controller.undo():
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()

    def _redo(self) -> None:
        if self.controller.redo():
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()

    def _cut(self) -> None:
        txt = self.controller.cut_selection_text()
        if txt:
            QApplication.clipboard().setText(txt)
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()

    def _copy(self) -> None:
        txt = self.controller.copy_selection_text()
        if txt:
            QApplication.clipboard().setText(txt)

    def _paste(self) -> None:
        raw = QApplication.clipboard().text()
        if raw and self.controller.insert_text(raw, overwrite=(self.canvas.edit_mode == "overwrite")):
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()

    def _find_motif(self) -> None:
        motif, ok = QInputDialog.getText(self, "Find Motif", "Enter nucleotide/AA motif:")
        if ok and motif:
            found = self.controller.find_motif(motif, start_pos=self.controller.cursor_pos + 1)
            if found is None:
                QMessageBox.information(self, "Not Found", f"Motif '{motif}' not found.")
            else:
                self.statusBar().showMessage(f"Found '{motif}' at {found[0] + 1}..{found[1] + 1}")
                self.canvas.viewport().update()

    def _open_plasmid_map(self) -> None:
        from .plasmid_map_window import QtPlasmidMapWindow

        win = QtPlasmidMapWindow(self.controller.record, parent=self)
        win.show()
        self._map_win = win

    def apply_and_close(self) -> None:
        if self._on_apply is not None:
            self._on_apply(self.controller.record.clone())
        self.close()
