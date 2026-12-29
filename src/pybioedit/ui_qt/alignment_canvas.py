"""Virtualized QPainter alignment canvas backed by AlignmentController."""

from __future__ import annotations

import time

from PySide6.QtCore import QEvent, QPoint, QRectF, Qt, QTimer, Signal
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontMetricsF,
    QKeyEvent,
    QMouseEvent,
    QPainter,
    QPen,
)
from PySide6.QtWidgets import QAbstractScrollArea, QApplication, QLineEdit, QScrollBar, QStyle, QToolTip

from ..config.preferences import UserPreferences
from ..controllers import AlignmentController
from ..models.analysis import (
    compute_consensus,
    compute_conservation_scores,
    identity_gradient_bin,
)


class QtAlignmentCanvas(QAbstractScrollArea):
    """HiDPI-native sequence alignment grid with shading modes, drag-selection, splitter, and tooltips."""

    status_changed = Signal(str)
    context_menu_requested = Signal(object, int)
    edit_mode_changed = Signal(str)
    sequence_renamed = Signal(int, str)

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
        self.consensus_threshold: float = preferences.consensus_threshold
        self.edit_mode: str = "insert"  # "insert" | "overwrite"
        self.tool_mode: str = "edit"  # "edit" | "slide"

        self.name_col_w: int = 210
        self.header_h: int = 46
        self.font_size: int = preferences.font_size
        self.cell_w: int = max(12, preferences.default_cell_w)
        self.cell_h: int = max(18, preferences.default_cell_h)

        self._resizing_splitter: bool = False
        self._dragging_block: bool = False
        self._dragging_name_row: int | None = None
        self._last_name_click_row: int | None = None
        self._last_name_click_ts: float = 0.0
        self._inline_rename_row: int | None = None
        self._inline_rename_edit: QLineEdit | None = None
        self._inline_rename_timer = QTimer(self)
        self._inline_rename_timer.setSingleShot(True)
        self._inline_rename_timer.timeout.connect(self._on_inline_rename_timer)

        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.viewport().setAutoFillBackground(False)
        self.viewport().setMouseTracking(True)

        # Separate horizontal scrollbars: one for sequence names, one for sequence columns
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self._hbar_extent: int = max(14, self.style().pixelMetric(QStyle.PixelMetric.PM_ScrollBarExtent))
        self.setViewportMargins(0, 0, 0, self._hbar_extent)

        self.name_hbar = QScrollBar(Qt.Orientation.Horizontal, self)
        self.seq_hbar = QScrollBar(Qt.Orientation.Horizontal, self)
        self.name_hbar.valueChanged.connect(lambda _v: self.viewport().update())
        self.seq_hbar.valueChanged.connect(lambda _v: self.viewport().update())
        self._position_hbars()
        self._sync_scrollbars()

    def horizontalScrollBar(self) -> QScrollBar:
        """Return the sequence-pane horizontal scrollbar."""
        return self.seq_hbar

    def _position_hbars(self) -> None:
        cr = self.contentsRect()
        vbar_w = self.verticalScrollBar().sizeHint().width() if self.verticalScrollBar().isVisible() else 0
        avail_w = max(1, cr.width() - vbar_w)
        y_bar = cr.bottom() - self._hbar_extent + 1
        nw = max(40, min(self.name_col_w, avail_w - 40))
        sw = max(1, avail_w - nw)
        self.name_hbar.setGeometry(cr.left(), y_bar, nw, self._hbar_extent)
        self.seq_hbar.setGeometry(cr.left() + nw, y_bar, sw, self._hbar_extent)

    def ensure_cell_visible(self, row: int, col: int) -> None:
        hbar = self.horizontalScrollBar()
        vbar = self.verticalScrollBar()
        vis_c = max(1, hbar.pageStep())
        vis_r = max(1, vbar.pageStep())
        if col < hbar.value() or col >= hbar.value() + vis_c:
            hbar.setValue(max(0, col - vis_c // 4))
        if row < vbar.value() or row >= vbar.value() + vis_r:
            vbar.setValue(max(0, row - vis_r // 4))

    def select_to_beginning(self) -> None:
        if not self.controller.records:
            return
        rows = sorted(self.controller.selected_rows) if self.controller.selected_rows else [self.controller.cursor_row]
        r0, r1 = rows[0], rows[-1]
        cur_c = max(0, min(self.controller.max_cols, self.controller.cursor_col))
        if cur_c > 0:
            self.controller.block_selection = (r0, r1, 0, cur_c - 1)
            self.controller.cursor_col = 0
            self.ensure_cell_visible(self.controller.cursor_row, 0)
            self.status_changed.emit(f"Selected columns 1..{cur_c}")
        else:
            self.controller.block_selection = None
            self.status_changed.emit("Already at beginning of sequence")
        self.viewport().update()

    def select_to_end(self) -> None:
        if not self.controller.records:
            return
        max_c = max(0, self.controller.max_cols - 1)
        rows = sorted(self.controller.selected_rows) if self.controller.selected_rows else [self.controller.cursor_row]
        r0, r1 = rows[0], rows[-1]
        cur_c = max(0, min(max_c, self.controller.cursor_col))
        self.controller.block_selection = (r0, r1, cur_c, max_c)
        self.controller.cursor_col = max_c
        self.ensure_cell_visible(self.controller.cursor_row, max_c)
        self.status_changed.emit(f'Selected columns {cur_c + 1}..{max_c + 1}')
        self.viewport().update()

    def set_edit_mode(self, mode: str) -> None:
        norm = "overwrite" if str(mode).strip().lower() == "overwrite" else "insert"
        if self.edit_mode != norm:
            self.edit_mode = norm
            self.edit_mode_changed.emit(norm)
        self.viewport().update()

    def set_preferences(self, prefs: UserPreferences) -> None:
        self.preferences = prefs
        self.font_size = prefs.font_size
        self.cell_w = max(12, prefs.default_cell_w)
        self.cell_h = max(18, prefs.default_cell_h)
        self.shade_mode = prefs.default_shade_mode
        self.consensus_threshold = prefs.consensus_threshold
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

        ui_font = QFont()
        ui_font.setPointSize(max(8, min(16, int(round(self.font_size * 0.85)))))
        ui_fm = QFontMetricsF(ui_font)
        max_name_px = 0
        for r_idx, rec in enumerate(self.controller.records):
            prefix = "[L] " if rec.locked else ""
            ref_tag = "* " if self.controller.reference_row == r_idx else ""
            ann_tag = f" [{len(rec.annotations)}]" if rec.annotations else ""
            full_label = f"{ref_tag}{prefix}{rec.name}{ann_tag}"
            max_name_px = max(max_name_px, int(ui_fm.horizontalAdvance(full_label)) + 20)
        self.name_hbar.setRange(0, max(0, max_name_px - self.name_col_w))
        self.name_hbar.setPageStep(max(20, self.name_col_w))
        self._position_hbars()

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._sync_scrollbars()

    def _pos_to_row_col(self, x: float, y: float) -> tuple[int | None, int | None]:
        if y < self.header_h or not self.controller.records:
            return (None, None)
        seq_font = QFont(self.preferences.font_family, self.font_size, QFont.Weight.Bold)
        eff_w = self._effective_cell_w(seq_font)
        eff_h = self._effective_cell_h(seq_font)
        row = self.verticalScrollBar().value() + int((y - self.header_h) // eff_h)
        if not (0 <= row < len(self.controller.records)):
            return (None, None)
        if x < self.name_col_w:
            return (row, None)
        col = self.horizontalScrollBar().value() + int((x - self.name_col_w) // eff_w)
        return (row, max(0, col))

    def paintEvent(self, _event) -> None:
        painter = QPainter(self.viewport())
        try:
            painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)

            vw = self.viewport().width()
            vh = self.viewport().height()
            ui_theme = self.preferences.resolved_ui_theme()
            nuc_palette = self.preferences.resolved_nuc_colors()
            aa_palette = self.preferences.resolved_aa_colors()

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

            consensus, freqs = compute_consensus(records)
            ref_idx = (
                self.controller.reference_row
                if (self.controller.reference_row is not None and 0 <= self.controller.reference_row < total_rows)
                else None
            )
            ref_rec = records[ref_idx] if ref_idx is not None else None
            blk = self.controller.normalized_block_selection()
            grid_pen = QPen(QColor(ui_theme["grid_outline"]))

            # Pre-cache QColor & QPen objects outside the cell loop
            is_dark = "dark" in (self.preferences.ui_theme or "").lower()
            canvas_bg = QColor(ui_theme["canvas_bg"])
            name_fg_pen = QPen(QColor(ui_theme["name_fg"]))
            default_cell = (canvas_bg, name_fg_pen)
            nuc_cache = {k.upper(): (QColor(bg), QPen(QColor(fg))) for k, (bg, fg) in nuc_palette.items()}
            aa_cache = {k.upper(): (QColor(bg), QPen(QColor(fg))) for k, (bg, fg) in aa_palette.items()}
            base_cache = nuc_cache if self.seq_type == "DNA" else aa_cache
            sel_bg = QColor(ui_theme["block_sel_bg"])
            if is_dark:
                id_bins = [
                    (QColor("#2c3840"), QPen(QColor("#cfd8dc"))),
                    (QColor("#374f5c"), QPen(QColor("#eceff1"))),
                    (QColor("#45697a"), QPen(QColor("#ffffff"))),
                    (QColor("#5c8aa0"), QPen(QColor("#ffffff"))),
                ]
            else:
                id_bins = [
                    (QColor("#cfd8dc"), QPen(QColor("#212121"))),
                    (QColor("#90a4ae"), QPen(QColor("#212121"))),
                    (QColor("#546e7a"), QPen(QColor("#ffffff"))),
                    (QColor("#263238"), QPen(QColor("#ffffff"))),
                ]
            dots_pen = QPen(QColor(ui_theme["ruler_fg"]))
            cursor_pen = QPen(QColor(ui_theme["block_sel_outline"] if is_dark else "#1565c0"), 2)
            shade_mode = self.shade_mode
            thresh = self.consensus_threshold
            cons_scores = (
                compute_conservation_scores(records)
                if shade_mode == "Conservation"
                else None
            )
            ref_match_freqs: list[float] | None = None
            if shade_mode == "Identity" and ref_rec is not None:
                ref_match_freqs = []
                for c_i in range(max_cols):
                    r_ch = ref_rec.seq[c_i].upper() if c_i < len(ref_rec.seq) else ""
                    if r_ch in ("", "-", ".", " "):
                        ref_match_freqs.append(0.0)
                        continue
                    valid_n = 0
                    match_n = 0
                    for rec_i in records:
                        ch_i = rec_i.seq[c_i].upper() if c_i < len(rec_i.seq) else ""
                        if ch_i not in ("", "-", ".", " "):
                            valid_n += 1
                            if ch_i == r_ch:
                                match_n += 1
                    ref_match_freqs.append((match_n / valid_n) if valid_n else 0.0)

            # Sequence grid cells
            painter.setFont(seq_font)
            for r_idx in range(scroll_y, end_row):
                rec = records[r_idx]
                y0 = self.header_h + (r_idx - scroll_y) * eff_h
                row_cache = aa_cache if rec.is_toggled_protein else base_cache
                for c_idx in range(scroll_x, end_col):
                    x0 = self.name_col_w + (c_idx - scroll_x) * eff_w
                    ch = rec.seq[c_idx] if c_idx < len(rec.seq) else " "
                    ch_up = ch.upper()
                    in_blk = (
                        blk is not None
                        and blk[0] <= r_idx <= blk[1]
                        and blk[2] <= c_idx <= blk[3]
                        and c_idx < len(rec.seq)
                    )

                    # Determine reference/consensus match for Identity & Dots modes
                    is_valid_base = bool(ch_up and ch_up not in ("-", ".", " "))
                    if ref_rec is not None:
                        ref_ch = ref_rec.seq[c_idx].upper() if c_idx < len(ref_rec.seq) else ""
                        is_id_match = bool(
                            is_valid_base
                            and ref_ch not in ("", "-", ".", " ")
                            and ch_up == ref_ch
                            and r_idx != ref_idx
                        )
                        is_dot_match = is_id_match
                    else:
                        cons_ch = consensus[c_idx].upper() if c_idx < len(consensus) else ""
                        col_freq = freqs[c_idx] if c_idx < len(freqs) else 0.0
                        matches_cons = bool(
                            is_valid_base
                            and cons_ch not in ("", "-", ".", " ")
                            and ch_up == cons_ch
                        )
                        is_id_match = matches_cons and (col_freq >= thresh)
                        # In Dots mode relative to the top consensus track, dot every base
                        # matching the displayed consensus character (consistent with SVG & Tk).
                        is_dot_match = matches_cons

                    disp_ch = ch
                    if shade_mode == "Identity":
                        if is_id_match:
                            id_freq = (
                                ref_match_freqs[c_idx]
                                if (ref_match_freqs is not None and c_idx < len(ref_match_freqs))
                                else (freqs[c_idx] if c_idx < len(freqs) else 0.0)
                            )
                            bin_idx = identity_gradient_bin(id_freq, thresh, len(id_bins))
                            if bin_idx >= 0:
                                bg_col, fg_pen = id_bins[bin_idx]
                            else:
                                bg_col, fg_pen = canvas_bg, name_fg_pen
                        else:
                            bg_col, fg_pen = canvas_bg, name_fg_pen
                    elif shade_mode == "Conservation":
                        c_score = cons_scores[c_idx] if (cons_scores is not None and c_idx < len(cons_scores)) else 0
                        min_score = thresh * 10.0
                        if is_valid_base and c_score >= min_score and c_score > 0:
                            base_bg, base_fg = aa_cache.get(ch_up, default_cell)
                            if base_bg == canvas_bg:
                                base_bg = QColor("#ffb300" if is_dark else "#f9a825")
                                base_fg = QPen(QColor("#212121"))
                            alpha = max(0.20, min(1.0, c_score / 11.0))
                            bg_col = QColor(
                                int(round(canvas_bg.red() * (1.0 - alpha) + base_bg.red() * alpha)),
                                int(round(canvas_bg.green() * (1.0 - alpha) + base_bg.green() * alpha)),
                                int(round(canvas_bg.blue() * (1.0 - alpha) + base_bg.blue() * alpha)),
                            )
                            fg_pen = base_fg if alpha >= 0.55 else name_fg_pen
                        else:
                            bg_col, fg_pen = canvas_bg, name_fg_pen
                    elif shade_mode == "Dots":
                        if is_dot_match:
                            disp_ch = "."
                            bg_col, fg_pen = canvas_bg, dots_pen
                        else:
                            bg_col, fg_pen = row_cache.get(ch_up, default_cell)
                    else:
                        bg_col, fg_pen = row_cache.get(ch_up, default_cell)

                    cell_rect = QRectF(x0, y0, eff_w, eff_h)
                    painter.fillRect(cell_rect, sel_bg if in_blk else bg_col)
                    if disp_ch and disp_ch != " ":
                        painter.setPen(fg_pen)
                        painter.drawText(cell_rect, Qt.AlignmentFlag.AlignCenter, disp_ch)

                    if r_idx == self.controller.cursor_row and c_idx == self.controller.cursor_col:
                        if self.edit_mode == "overwrite":
                            ovr_fill = QColor(cursor_pen.color())
                            ovr_fill.setAlpha(45)
                            painter.fillRect(cell_rect.adjusted(1, 1, -1, -1), ovr_fill)
                            painter.setPen(cursor_pen)
                            painter.drawRect(cell_rect.adjusted(1, 1, -1, -1))
                        else:
                            painter.setPen(QPen(cursor_pen.color(), 2.5))
                            cx = int(x0) + (2 if c_idx == scroll_x else 0)
                            painter.drawLine(cx, int(y0 + 1), cx, int(y0 + eff_h - 1))

            # Draw cursor if positioned right after the last column (end-of-row insertion)
            cur_r = self.controller.cursor_row
            cur_c = self.controller.cursor_col
            if scroll_y <= cur_r < end_row and cur_c == end_col and end_col == total_cols:
                y0 = self.header_h + (cur_r - scroll_y) * eff_h
                x0 = self.name_col_w + (cur_c - scroll_x) * eff_w
                end_rect = QRectF(x0, y0, eff_w, eff_h)
                if self.edit_mode == "overwrite":
                    ovr_fill = QColor(cursor_pen.color())
                    ovr_fill.setAlpha(45)
                    painter.fillRect(end_rect.adjusted(1, 1, -1, -1), ovr_fill)
                    painter.setPen(cursor_pen)
                    painter.drawRect(end_rect.adjusted(1, 1, -1, -1))
                else:
                    painter.setPen(cursor_pen)
                    painter.drawLine(int(x0), int(y0 + 1), int(x0), int(y0 + eff_h - 1))

            # Top ruler & consensus/reference header
            painter.fillRect(self.name_col_w, 0, vw - self.name_col_w, self.header_h, QColor(ui_theme["header_bg"]))
            hdr_pen = QPen(QColor(ui_theme["ruler_fg"]))
            cons_pen = QPen(QColor(ui_theme["header_fg"]))
            for c_idx in range(scroll_x, end_col):
                x0 = self.name_col_w + (c_idx - scroll_x) * eff_w
                pos_1 = c_idx + 1
                if pos_1 == 1 or pos_1 % 10 == 0:
                    painter.setFont(ui_font)
                    painter.setPen(hdr_pen)
                    painter.drawText(QRectF(x0, 2, eff_w * 4, 18), Qt.AlignmentFlag.AlignLeft, str(pos_1))
                hdr_ch = (
                    (ref_rec.seq[c_idx] if c_idx < len(ref_rec.seq) else " ")
                    if ref_rec is not None
                    else (consensus[c_idx] if c_idx < len(consensus) else "")
                )
                if hdr_ch:
                    painter.setFont(seq_font)
                    painter.setPen(cons_pen)
                    painter.drawText(
                        QRectF(x0, 22, eff_w, self.header_h - 22),
                        Qt.AlignmentFlag.AlignCenter,
                        hdr_ch,
                    )

            # Left sequence name pane (with pixel-accurate Qt eliding)
            painter.setFont(ui_font)
            name_active_col = QColor(ui_theme["name_active_bg"])
            name_bg_col = QColor(ui_theme["name_bg"])
            locked_pen = QPen(QColor("#ff8a80" if is_dark else "#b71c1c"))
            for r_idx in range(scroll_y, end_row):
                rec = records[r_idx]
                y0 = self.header_h + (r_idx - scroll_y) * eff_h
                is_sel = r_idx in self.controller.selected_rows
                name_rect = QRectF(0, y0, self.name_col_w, eff_h)
                painter.fillRect(name_rect, name_active_col if is_sel else name_bg_col)
                painter.setPen(grid_pen)
                painter.drawRect(name_rect)

                prefix = "[L] " if rec.locked else ""
                ref_tag = "* " if ref_idx == r_idx else ""
                ann_tag = f" [{len(rec.annotations)}]" if rec.annotations else ""
                full_label = f"{ref_tag}{prefix}{rec.name}{ann_tag}"
                name_scroll_x = self.name_hbar.value()
                painter.save()
                painter.setClipRect(name_rect.adjusted(4, 0, -4, 0))
                painter.setPen(locked_pen if rec.locked else name_fg_pen)
                painter.drawText(
                    QRectF(8.0 - name_scroll_x, y0, max(self.name_col_w, ui_fm.horizontalAdvance(full_label) + 24.0), eff_h),
                    Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                    full_label,
                )
                painter.restore()

            # Top-left corner header
            corner_rect = QRectF(0, 0, self.name_col_w, self.header_h)
            painter.fillRect(corner_rect, QColor(ui_theme["corner_bg"]))
            painter.setPen(QColor(ui_theme["splitter_fg"]))
            painter.drawRect(corner_rect)
            painter.setPen(name_fg_pen)
            painter.drawText(QRectF(8, 4, self.name_col_w - 12, 18), Qt.AlignmentFlag.AlignLeft, f"Sequences: {total_rows}")
            painter.setPen(cons_pen)
            cons_label = f"Ref: {ref_rec.name}" if ref_rec is not None else "Ref: Consensus"
            elided_cons = ui_fm.elidedText(cons_label, Qt.TextElideMode.ElideRight, max(16.0, self.name_col_w - 14.0))
            painter.drawText(QRectF(8, 24, self.name_col_w - 12, 18), Qt.AlignmentFlag.AlignLeft, elided_cons)

            # Vertical divider
            splitter_col = QColor("#1565c0") if self._resizing_splitter else QColor(ui_theme["splitter_fg"])
            painter.setPen(QPen(splitter_col, 3 if self._resizing_splitter else 2))
            painter.drawLine(self.name_col_w, 0, self.name_col_w, vh)
        finally:
            painter.end()


    def _on_inline_rename_timer(self) -> None:
        row = self._last_name_click_row
        if row is not None and 0 <= row < len(self.controller.records):
            self.begin_inline_rename(row)

    def begin_inline_rename(self, row: int) -> bool:
        """Open an inline QLineEdit over the sequence-name cell for `row`."""
        self._inline_rename_timer.stop()
        if not (0 <= row < len(self.controller.records)):
            return False
        self.cancel_inline_rename()

        scroll_y = self.verticalScrollBar().value()
        eff_h = max(14, int(self.cell_h))
        y0 = int(self.header_h + (row - scroll_y) * eff_h)
        if y0 < self.header_h or y0 + eff_h > self.viewport().height():
            self.verticalScrollBar().setValue(max(0, row))
            scroll_y = self.verticalScrollBar().value()
            y0 = int(self.header_h + (row - scroll_y) * eff_h)

        rec = self.controller.records[row]
        edit = QLineEdit(rec.name, self.viewport())
        edit.setGeometry(2, y0 + 1, max(40, int(self.name_col_w) - 4), max(16, eff_h - 2))
        edit.selectAll()
        edit.returnPressed.connect(self.commit_inline_rename)
        edit.editingFinished.connect(self.commit_inline_rename)
        edit.installEventFilter(self)
        edit.show()
        edit.setFocus(Qt.FocusReason.MouseFocusReason)

        self._inline_rename_row = row
        self._inline_rename_edit = edit
        return True

    def commit_inline_rename(self) -> None:
        edit = self._inline_rename_edit
        row = self._inline_rename_row
        if edit is None or row is None:
            return
        self._inline_rename_edit = None
        self._inline_rename_row = None
        new_name = edit.text().strip()
        edit.deleteLater()
        if 0 <= row < len(self.controller.records) and new_name:
            rec = self.controller.records[row]
            if new_name != rec.name:
                self.controller.push_undo()
                rec.name = new_name
                self.sequence_renamed.emit(row, new_name)
                self.status_changed.emit(f"Renamed sequence to: {new_name}")
        self.viewport().update()
        self.setFocus()

    def cancel_inline_rename(self) -> None:
        self._inline_rename_timer.stop()
        edit = self._inline_rename_edit
        self._inline_rename_edit = None
        self._inline_rename_row = None
        if edit is not None:
            edit.deleteLater()
            self.viewport().update()

    def eventFilter(self, obj, event) -> bool:
        if obj is self._inline_rename_edit and event.type() == QEvent.Type.KeyPress:
            if event.key() == Qt.Key.Key_Escape:
                self.cancel_inline_rename()
                self.setFocus()
                return True
        return super().eventFilter(obj, event)

    def mouseDoubleClickEvent(self, event: QMouseEvent) -> None:
        self._inline_rename_timer.stop()
        super().mouseDoubleClickEvent(event)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        self.commit_inline_rename()
        pos = event.position()
        if abs(pos.x() - self.name_col_w) <= 5.0 and event.button() == Qt.MouseButton.LeftButton:
            self._resizing_splitter = True
            self.viewport().setCursor(Qt.CursorShape.SplitHCursor)
            return

        if pos.y() < self.header_h:
            if event.button() == Qt.MouseButton.RightButton:
                gpos = event.globalPosition().toPoint()
                self.context_menu_requested.emit(gpos, -1)
            return

        row, col = self._pos_to_row_col(pos.x(), pos.y())
        if row is None:
            return

        if event.button() == Qt.MouseButton.RightButton:
            self.controller.cursor_row = row
            if row not in self.controller.selected_rows:
                self.controller.selected_rows = {row}
            self.viewport().update()
            gpos = event.globalPosition().toPoint()
            self.context_menu_requested.emit(gpos, row)
            return

        mods = event.modifiers()
        prev_row = self.controller.cursor_row
        prev_col = self.controller.cursor_col
        self.controller.cursor_row = row
        if col is None:
            if mods & Qt.KeyboardModifier.ControlModifier:
                if row in self.controller.selected_rows:
                    self.controller.selected_rows.discard(row)
                else:
                    self.controller.selected_rows.add(row)
            elif mods & Qt.KeyboardModifier.ShiftModifier and self.controller.selected_rows:
                anchor = min(self.controller.selected_rows)
                lo, hi = min(anchor, row), max(anchor, row)
                self.controller.selected_rows = set(range(lo, hi + 1))
            else:
                was_already_selected = (
                    self.controller.selected_rows == {row}
                    and self._last_name_click_row == row
                )
                now_ts = time.monotonic()
                dbl_ms = max(250, QApplication.doubleClickInterval())
                elapsed_ms = (now_ts - self._last_name_click_ts) * 1000.0
                self.controller.selected_rows = {row}
                self._dragging_name_row = row
                self._last_name_click_row = row
                self._last_name_click_ts = now_ts
                if was_already_selected and dbl_ms <= elapsed_ms <= 2500.0:
                    self._inline_rename_timer.start(dbl_ms)
                else:
                    self._inline_rename_timer.stop()
            self.status_changed.emit(f"Selected: {self.controller.records[row].name}")
        else:
            max_c = self.controller.max_cols
            if max_c > 0:
                col = min(col, max_c - 1)
            if mods & Qt.KeyboardModifier.ShiftModifier:
                anchor = self.controller.block_drag_anchor
                if anchor is None:
                    a_row = prev_row if 0 <= prev_row < len(self.controller.records) else row
                    a_col = max(0, prev_col)
                    if max_c > 0:
                        a_col = min(a_col, max_c - 1)
                    anchor = (a_row, a_col)
                self.controller.block_drag_anchor = anchor
                r0, r1 = min(anchor[0], row), max(anchor[0], row)
                c0, c1 = min(anchor[1], col), max(anchor[1], col)
                self.controller.block_selection = (r0, r1, c0, c1)
                self.controller.cursor_col = col
                self.controller.selected_rows = {
                    r
                    for r in range(r0, r1 + 1)
                    if c0 < len(self.controller.records[r].seq)
                }
                self._dragging_block = False
                self.status_changed.emit(
                    f"Block Selection: Rows {r0 + 1}-{r1 + 1}, Cols {c0 + 1}-{c1 + 1} ({c1 - c0 + 1} cols)"
                )
            else:
                self.controller.selected_rows = {row}
                self.controller.cursor_col = col
                self.controller.block_drag_anchor = (row, col)
                self.controller.block_selection = None
                self._dragging_block = True
                self.status_changed.emit(
                    f"Row {row + 1} ({self.controller.records[row].name}), Col {col + 1}"
                )
        self.viewport().update()

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        pos = event.position()
        if self._resizing_splitter:
            self.name_col_w = max(90, min(450, int(pos.x())))
            self._sync_scrollbars()
            self.viewport().update()
            return

        if self._dragging_block and self.controller.block_drag_anchor is not None:
            row, col = self._pos_to_row_col(pos.x(), pos.y())
            if row is not None and col is not None:
                max_c = self.controller.max_cols
                if max_c > 0:
                    col = min(col, max_c - 1)
                ar, ac = self.controller.block_drag_anchor
                self.controller.cursor_row = row
                self.controller.cursor_col = col
                if col < ac:
                    c0, c1 = col, ac - 1
                elif col > ac:
                    c0, c1 = ac, col
                else:
                    c0, c1 = ac, ac
                r0, r1 = min(ar, row), max(ar, row)
                self.controller.block_selection = (r0, r1, c0, c1)
                self.controller.selected_rows = {
                    r
                    for r in range(r0, r1 + 1)
                    if c0 < len(self.controller.records[r].seq)
                }
                self.viewport().update()
            return

        if abs(pos.x() - self.name_col_w) <= 5.0:
            self.viewport().setCursor(Qt.CursorShape.SplitHCursor)
        else:
            self.viewport().setCursor(Qt.CursorShape.ArrowCursor)

        # Hover tooltip
        row, col = self._pos_to_row_col(pos.x(), pos.y())
        if row is not None and 0 <= row < len(self.controller.records):
            rec = self.controller.records[row]
            if col is None:
                tip = (
                    f"{rec.name} | {len(rec.ungapped_sequence_str)} bp ({rec.topology}) "
                    f"| {len(rec.annotations)} feature(s)"
                )
            else:
                ch = rec.seq[col] if col < len(rec.seq) else "-"
                ungapped_pos = sum(1 for c in rec.seq[: col + 1] if c != "-")
                tip = f"{rec.name} | Col {col + 1} (ungapped {ungapped_pos}): {ch}"
            QToolTip.showText(event.globalPosition().toPoint(), tip, self.viewport())
        else:
            QToolTip.hideText()

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        if self._resizing_splitter:
            self._resizing_splitter = False
            self.viewport().setCursor(Qt.CursorShape.ArrowCursor)
            self.viewport().update()
            return
        if self._dragging_name_row is not None:
            pos = event.position()
            dst_row, _ = self._pos_to_row_col(pos.x(), pos.y())
            src_row = self._dragging_name_row
            self._dragging_name_row = None
            if dst_row is not None and dst_row != src_row:
                if self.controller.reorder_sequence(src_row, dst_row):
                    self.status_changed.emit(f"Moved sequence to row {dst_row + 1}")
                    self.viewport().update()
            return
        self._dragging_block = False

    def keyPressEvent(self, event: QKeyEvent) -> None:
        key = event.key()
        mods = event.modifiers()
        ctrl = bool(mods & Qt.KeyboardModifier.ControlModifier)
        shift = bool(mods & Qt.KeyboardModifier.ShiftModifier)
        if ctrl and key == Qt.Key.Key_Home:
            self.select_to_beginning()
            return
        if ctrl and key == Qt.Key.Key_End:
            self.select_to_end()
            return
        if key == Qt.Key.Key_Left:
            if shift:
                self.controller.extend_block_selection(0, -1)
            else:
                self.controller.block_selection = None
                self.controller.cursor_col = max(0, self.controller.cursor_col - 1)
        elif key == Qt.Key.Key_Right:
            if shift:
                self.controller.extend_block_selection(0, 1)
            else:
                self.controller.block_selection = None
                self.controller.cursor_col = min(self.controller.max_cols, self.controller.cursor_col + 1)
        elif key == Qt.Key.Key_Up:
            if shift:
                self.controller.extend_block_selection(-1, 0)
            else:
                self.controller.block_selection = None
                self.controller.cursor_row = max(0, self.controller.cursor_row - 1)
                self.controller.selected_rows = {self.controller.cursor_row}
        elif key == Qt.Key.Key_Down:
            if shift:
                self.controller.extend_block_selection(1, 0)
            else:
                self.controller.block_selection = None
                self.controller.cursor_row = min(max(0, len(self.controller.records) - 1), self.controller.cursor_row + 1)
                self.controller.selected_rows = {self.controller.cursor_row}
        elif key == Qt.Key.Key_Backspace:
            self.controller.delete_char(backspace=True)
        elif key == Qt.Key.Key_Delete:
            self.controller.delete_char(backspace=False)
        elif key == Qt.Key.Key_Insert:
            next_mode = "overwrite" if self.edit_mode == "insert" else "insert"
            self.set_edit_mode(next_mode)
            self.status_changed.emit(f"Edit mode: {next_mode.title()}")
            return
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
