"""Virtualized QPainter alignment canvas backed by AlignmentController."""

from __future__ import annotations

from PySide6.QtCore import QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QKeyEvent, QMouseEvent, QPainter, QPen
from PySide6.QtWidgets import QAbstractScrollArea

from ..config.preferences import UserPreferences
from ..controllers import AlignmentController
from ..models.analysis import compute_consensus


class QtAlignmentCanvas(QAbstractScrollArea):
    """HiDPI-native sequence alignment grid with name pane, consensus header, and keyboard/mouse editing."""

    status_changed = Signal(str)

    def __init__(
        self,
        controller: AlignmentController,
        preferences: UserPreferences,
        parent=None,
    ):
        super().__init__(parent)
        self.controller = controller
        self.preferences = preferences
        self.seq_type: str = "DNA"
        self.shade_mode: str = preferences.default_shade_mode
        self.edit_mode: str = "insert"  # "insert" | "overwrite"
        self.tool_mode: str = "edit"  # "edit" | "slide"

        self.name_col_w: int = 210
        self.header_h: int = 46
        self.font_size: int = preferences.font_size
        self.cell_w: int = max(12, preferences.default_cell_w)
        self.cell_h: int = max(18, preferences.default_cell_h)

        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.viewport().setAutoFillBackground(False)
        self._sync_scrollbars()

    def set_preferences(self, prefs: UserPreferences) -> None:
        self.preferences = prefs
        self.font_size = prefs.font_size
        self.cell_w = max(12, prefs.default_cell_w)
        self.cell_h = max(18, prefs.default_cell_h)
        self._sync_scrollbars()
        self.viewport().update()

    def zoom(self, delta: int) -> None:
        self.font_size = max(7, min(28, self.font_size + delta))
        self.cell_w = max(10, min(36, self.cell_w + delta))
        self.cell_h = max(16, min(42, self.cell_h + delta))
        self._sync_scrollbars()
        self.viewport().update()

    def _effective_cell_w(self, seq_font: QFont) -> float:
        fm = QFontMetricsF(seq_font)
        return max(float(self.cell_w), fm.horizontalAdvance("W") + 4.0)

    def _effective_cell_h(self, seq_font: QFont) -> float:
        fm = QFontMetricsF(seq_font)
        return max(float(self.cell_h), fm.height() + 6.0)

    def _sync_scrollbars(self) -> None:
        seq_font = QFont(self.preferences.font_family, self.font_size, QFont.Weight.Bold)
        cw = self._effective_cell_w(seq_font)
        ch = self._effective_cell_h(seq_font)

        vw = max(1, self.viewport().width() - self.name_col_w)
        vh = max(1, self.viewport().height() - self.header_h)
        vis_cols = max(1, int(vw // cw))
        vis_rows = max(1, int(vh // ch))

        total_cols = self.controller.max_cols
        total_rows = len(self.controller.records)

        hbar = self.horizontalScrollBar()
        vbar = self.verticalScrollBar()
        hbar.setRange(0, max(0, total_cols - vis_cols))
        hbar.setPageStep(vis_cols)
        vbar.setRange(0, max(0, total_rows - vis_rows))
        vbar.setPageStep(vis_rows)

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._sync_scrollbars()

    def paintEvent(self, _event) -> None:
        painter = QPainter(self.viewport())
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)

        vw = self.viewport().width()
        vh = self.viewport().height()
        ui_theme = self.preferences.resolved_ui_theme()
        nuc_palette = self.preferences.resolved_nuc_colors()
        aa_palette = self.preferences.resolved_aa_colors()
        base_palette = nuc_palette if self.seq_type == "DNA" else aa_palette

        painter.fillRect(0, 0, vw, vh, QColor(ui_theme["canvas_bg"]))

        seq_font = QFont(self.preferences.font_family, self.font_size, QFont.Weight.Bold)
        ui_font = QFont()
        ui_font.setPointSize(max(8, min(18, int(round(self.font_size * 0.9)))))
        ui_fm = QFontMetricsF(ui_font)

        eff_w = self._effective_cell_w(seq_font)
        eff_h = self._effective_cell_h(seq_font)

        scroll_x = self.horizontalScrollBar().value()
        scroll_y = self.verticalScrollBar().value()
        records = self.controller.records
        total_rows = len(records)
        total_cols = self.controller.max_cols

        vis_cols = int((vw - self.name_col_w) // eff_w) + 2
        vis_rows = int((vh - self.header_h) // eff_h) + 2
        end_row = min(total_rows, scroll_y + vis_rows)
        end_col = min(total_cols, scroll_x + vis_cols)

        consensus, _freqs = compute_consensus(records)
        blk = self.controller.normalized_block_selection()
        grid_pen = QPen(QColor(ui_theme["grid_outline"]))

        # Pre-cache QColor & QPen objects outside the cell loop
        default_cell = (QColor("#ffffff"), QPen(QColor("#212121")))
        nuc_cache = {k.upper(): (QColor(bg), QPen(QColor(fg))) for k, (bg, fg) in nuc_palette.items()}
        aa_cache = {k.upper(): (QColor(bg), QPen(QColor(fg))) for k, (bg, fg) in aa_palette.items()}
        base_cache = nuc_cache if self.seq_type == "DNA" else aa_cache
        sel_bg = QColor("#bbdefb")
        cursor_pen = QPen(QColor("#1565c0"), 2)

        # Sequence grid cells
        painter.setFont(seq_font)
        for r_idx in range(scroll_y, end_row):
            rec = records[r_idx]
            y0 = self.header_h + (r_idx - scroll_y) * eff_h
            row_cache = aa_cache if rec.is_toggled_protein else base_cache
            for c_idx in range(scroll_x, end_col):
                x0 = self.name_col_w + (c_idx - scroll_x) * eff_w
                ch = rec.seq[c_idx] if c_idx < len(rec.seq) else " "
                bg_col, fg_pen = row_cache.get(ch.upper(), default_cell)
                in_blk = (
                    blk is not None
                    and blk[0] <= r_idx <= blk[1]
                    and blk[2] <= c_idx <= blk[3]
                )
                cell_rect = QRectF(x0, y0, eff_w, eff_h)
                painter.fillRect(cell_rect, sel_bg if in_blk else bg_col)
                if ch and ch != " ":
                    painter.setPen(fg_pen)
                    painter.drawText(cell_rect, Qt.AlignmentFlag.AlignCenter, ch)

                if r_idx == self.controller.cursor_row and c_idx == self.controller.cursor_col:
                    painter.setPen(cursor_pen)
                    painter.drawRect(cell_rect.adjusted(1, 1, -1, -1))

        # Top ruler & consensus header
        painter.fillRect(self.name_col_w, 0, vw - self.name_col_w, self.header_h, QColor("#eceff1"))
        painter.setFont(ui_font)
        painter.setPen(QColor("#37474f"))
        for c_idx in range(scroll_x, end_col):
            x0 = self.name_col_w + (c_idx - scroll_x) * eff_w
            pos_1 = c_idx + 1
            if pos_1 == 1 or pos_1 % 10 == 0:
                painter.drawText(QRectF(x0, 2, eff_w * 4, 18), Qt.AlignmentFlag.AlignLeft, str(pos_1))
            if c_idx < len(consensus):
                painter.setFont(seq_font)
                painter.setPen(QColor("#1a237e"))
                painter.drawText(
                    QRectF(x0, 22, eff_w, self.header_h - 22),
                    Qt.AlignmentFlag.AlignCenter,
                    consensus[c_idx],
                )
                painter.setFont(ui_font)
                painter.setPen(QColor("#37474f"))

        # Left sequence name pane (with pixel-accurate Qt eliding)
        painter.setFont(ui_font)
        for r_idx in range(scroll_y, end_row):
            rec = records[r_idx]
            y0 = self.header_h + (r_idx - scroll_y) * eff_h
            is_sel = r_idx in self.controller.selected_rows
            bg_hex = ui_theme["name_active_bg"] if is_sel else ui_theme["name_bg"]
            name_rect = QRectF(0, y0, self.name_col_w, eff_h)
            painter.fillRect(name_rect, QColor(bg_hex))
            painter.setPen(grid_pen)
            painter.drawRect(name_rect)

            prefix = "[L] " if rec.locked else ""
            ann_tag = f" [{len(rec.annotations)}]" if rec.annotations else ""
            full_label = f"{prefix}{rec.name}{ann_tag}"
            elided = ui_fm.elidedText(full_label, Qt.TextElideMode.ElideRight, max(16.0, self.name_col_w - 14.0))
            painter.setPen(QColor("#b71c1c" if rec.locked else "#212121"))
            painter.drawText(name_rect.adjusted(8, 0, -6, 0), Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, elided)

        # Top-left corner header
        corner_rect = QRectF(0, 0, self.name_col_w, self.header_h)
        painter.fillRect(corner_rect, QColor("#cfd8dc"))
        painter.setPen(QColor("#90a4ae"))
        painter.drawRect(corner_rect)
        painter.setPen(QColor("#212121"))
        painter.drawText(QRectF(8, 4, self.name_col_w - 12, 18), Qt.AlignmentFlag.AlignLeft, f"Sequences: {total_rows}")
        painter.setPen(QColor("#1a237e"))
        painter.drawText(QRectF(8, 24, self.name_col_w - 12, 18), Qt.AlignmentFlag.AlignLeft, "Consensus")

        # Vertical divider
        painter.setPen(QPen(QColor("#90a4ae"), 2))
        painter.drawLine(self.name_col_w, 0, self.name_col_w, vh)
        painter.end()

    def mousePressEvent(self, event: QMouseEvent) -> None:
        pos = event.position()
        seq_font = QFont(self.preferences.font_family, self.font_size, QFont.Weight.Bold)
        eff_w = self._effective_cell_w(seq_font)
        eff_h = self._effective_cell_h(seq_font)

        if pos.y() < self.header_h or not self.controller.records:
            return
        row = self.verticalScrollBar().value() + int((pos.y() - self.header_h) // eff_h)
        if not (0 <= row < len(self.controller.records)):
            return

        self.controller.cursor_row = row
        self.controller.selected_rows = {row}
        if pos.x() >= self.name_col_w:
            col = self.horizontalScrollBar().value() + int((pos.x() - self.name_col_w) // eff_w)
            self.controller.cursor_col = max(0, col)
            self.controller.block_selection = None
            self.status_changed.emit(
                f"Row {row + 1} ({self.controller.records[row].name}), Col {self.controller.cursor_col + 1}"
            )
        else:
            self.status_changed.emit(f"Selected: {self.controller.records[row].name}")
        self.viewport().update()

    def keyPressEvent(self, event: QKeyEvent) -> None:
        key = event.key()
        if key == Qt.Key.Key_Left:
            self.controller.cursor_col = max(0, self.controller.cursor_col - 1)
        elif key == Qt.Key.Key_Right:
            self.controller.cursor_col = min(self.controller.max_cols, self.controller.cursor_col + 1)
        elif key == Qt.Key.Key_Up:
            self.controller.cursor_row = max(0, self.controller.cursor_row - 1)
            self.controller.selected_rows = {self.controller.cursor_row}
        elif key == Qt.Key.Key_Down:
            self.controller.cursor_row = min(max(0, len(self.controller.records) - 1), self.controller.cursor_row + 1)
            self.controller.selected_rows = {self.controller.cursor_row}
        elif key == Qt.Key.Key_Backspace:
            self.controller.delete_char(backspace=True)
        elif key == Qt.Key.Key_Delete:
            self.controller.delete_char(backspace=False)
        else:
            txt = event.text()
            if txt and len(txt) == 1 and (txt.isalpha() or txt in "-.*"):
                if self.tool_mode == "slide" and txt == "-":
                    self.controller.slide_row(self.controller.cursor_row, self.controller.cursor_col, 1)
                else:
                    self.controller.insert_char(txt.upper(), overwrite=(self.edit_mode == "overwrite"))
            else:
                super().keyPressEvent(event)
                return
        self._sync_scrollbars()
        self.viewport().update()
