"""PySide6 SequenceEditorWindow backed by SequenceEditorController."""

from __future__ import annotations

from typing import Callable

from PySide6.QtCore import QPoint, QPointF, QRectF, QSize, Qt, Signal
from PySide6.QtGui import QAction, QColor, QFont, QFontMetricsF, QKeyEvent, QKeySequence, QMouseEvent, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QAbstractScrollArea,
    QApplication,
    QColorDialog,
    QCheckBox,
    QComboBox,
    QDialog,
    QFormLayout,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMenu,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QToolBar,
    QVBoxLayout,
)

from ..config.preferences import UserPreferences, load_preferences
from ..constants import ANNOTATION_COLOR_PALETTE, CODON_TABLE, COMPLEMENT_MAP
from ..controllers import SequenceEditorController
from ..models import SequenceAnnotation, SequenceRecord, compute_annotated_translations
from .icons import get_qicon


def _pack_line_annotations(
    annotations: list[SequenceAnnotation],
    start_i: int,
    end_i: int,
    seq_len: int | None = None,
) -> list[tuple[int, int, int, list[tuple[int, int]], SequenceAnnotation]]:
    """Assign overlapping annotations on [start_i, end_i) to stacked lanes, preserving multi-exon segments."""
    spans: list[tuple[int, int, list[tuple[int, int]], SequenceAnnotation]] = []
    for ann in annotations:
        segs = ann.resolved_segments(seq_len)
        if not segs:
            continue
        feat_s = segs[0][0] - 1
        feat_e = segs[-1][1] - 1
        a_s = max(start_i, feat_s)
        a_e = min(end_i - 1, feat_e)
        if a_e >= a_s:
            spans.append((a_s, a_e, segs, ann))
    spans.sort(key=lambda t: (t[0], -(t[1] - t[0])))

    lane_ends: list[int] = []
    placed: list[tuple[int, int, int, list[tuple[int, int]], SequenceAnnotation]] = []
    for a_s, a_e, segs, ann in spans:
        assigned = None
        for lane_idx, last_end in enumerate(lane_ends):
            if a_s > last_end:
                lane_ends[lane_idx] = a_e
                assigned = lane_idx
                break
        if assigned is None:
            assigned = len(lane_ends)
            lane_ends.append(a_e)
        placed.append((assigned, a_s, a_e, segs, ann))
    return placed


def _hex_luminance(hex_color: str) -> float:
    s = (hex_color or "").strip().lstrip("#")
    if len(s) == 3:
        s = "".join(c * 2 for c in s)
    if len(s) != 6:
        return 0.5
    try:
        r = int(s[0:2], 16) / 255.0
        g = int(s[2:4], 16) / 255.0
        b = int(s[4:6], 16) / 255.0
    except ValueError:
        return 0.5
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def _choose_contrast_aa_hex(bg_hex: str, fg_hex: str, canvas_bg_hex: str) -> str:
    """Choose a readable amino-acid text color against `canvas_bg_hex` for reading-frame rows."""
    canvas_lum = _hex_luminance(canvas_bg_hex)
    fg_lum = _hex_luminance(fg_hex)
    bg_lum = _hex_luminance(bg_hex)
    if abs(fg_lum - canvas_lum) >= 0.35:
        return fg_hex
    if abs(bg_lum - canvas_lum) >= 0.30:
        return bg_hex
    return "#1b2631" if canvas_lum >= 0.5 else "#f5f5f5"


class _QtSeqEditorCanvas(QAbstractScrollArea):
    """Wrapped chunk-of-10 sequence & stacked-annotation canvas with numbered ruler and drag selection."""

    status_changed = Signal(str)
    context_menu_requested = Signal(object, object, int)
    annotation_double_clicked = Signal(int)
    edit_mode_changed = Signal(str)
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
        self.translation_frames: int = 0
        self.active_reading_frames: set[int] = set()
        self.active_rev_reading_frames: set[int] = set()
        self.show_annotated_translations: bool = False
        self.residues_per_line = 60
        self.ruler_h = 20.0
        self.lane_h = 15.0
        self.lane_gap = 3.0
        self._line_rects: list[tuple[float, float, int, int]] = []
        self._ann_hit_rects: list[tuple[QRectF, int]] = []
        self._sel_anchor: int | None = None
        self._dragging: bool = False
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self._sync_scrollbars()

    def zoom(self, delta: int) -> None:
        self.font_size = max(7, min(26, self.font_size + delta))
        self._sync_scrollbars()
        self.viewport().update()

    def set_translation_frames(self, frames: int) -> None:
        cnt = max(0, min(3, int(frames)))
        self.translation_frames = cnt
        self.active_reading_frames = set(range(cnt))
        self._sync_scrollbars()
        self.viewport().update()

    def set_reading_frame_enabled(self, frame_idx: int, enabled: bool) -> None:
        if frame_idx not in (0, 1, 2):
            return
        if enabled:
            self.active_reading_frames.add(frame_idx)
        else:
            self.active_reading_frames.discard(frame_idx)
        self.translation_frames = len(self.active_reading_frames)
        self._sync_scrollbars()
        self.viewport().update()

    def set_rev_reading_frame_enabled(self, frame_idx: int, enabled: bool) -> None:
        if frame_idx not in (0, 1, 2):
            return
        if enabled:
            self.active_rev_reading_frames.add(frame_idx)
        else:
            self.active_rev_reading_frames.discard(frame_idx)
        self._sync_scrollbars()
        self.viewport().update()

    def set_show_annotated_translations(self, enabled: bool) -> None:
        self.show_annotated_translations = bool(enabled)
        self._sync_scrollbars()
        self.viewport().update()

    def select_to_beginning(self) -> None:
        n = len(self.controller.record.seq)
        if n <= 0:
            return
        cur = max(0, min(n, self.controller.cursor_pos))
        if cur > 0:
            self._sel_anchor = cur
            self.controller.selection = (0, cur - 1)
            self.controller.cursor_pos = 0
            self.verticalScrollBar().setValue(0)
            self.status_changed.emit(f"Selected 1..{cur} ({cur} residues)")
        else:
            self.controller.selection = None
            self.status_changed.emit("Already at beginning of sequence")
        self.viewport().update()

    def select_to_end(self) -> None:
        n = len(self.controller.record.seq)
        if n <= 0:
            return
        cur = max(0, min(n - 1, self.controller.cursor_pos))
        self._sel_anchor = cur
        self.controller.selection = (cur, n - 1)
        self.controller.cursor_pos = n - 1
        self.verticalScrollBar().setValue(self.verticalScrollBar().maximum())
        self.status_changed.emit(f'Selected {cur + 1}..{n} ({n - cur} residues)')
        self.viewport().update()

    def set_edit_mode(self, mode: str) -> None:
        norm = "overwrite" if str(mode).strip().lower() == "overwrite" else "insert"
        if self.edit_mode != norm:
            self.edit_mode = norm
            self.edit_mode_changed.emit(norm)
        self.viewport().update()

    def _metrics(self) -> tuple[QFont, float, float]:
        seq_font = QFont(self.preferences.font_family, self.font_size, QFont.Weight.Bold)
        fm = QFontMetricsF(seq_font)
        cw = max(10.0, fm.horizontalAdvance("W") + 4.0)
        ch = max(18.0, fm.height() + 6.0)
        return seq_font, cw, ch

    def ensure_pos_visible(self, pos_0: int) -> None:
        """Scroll the sequence editor vertically so 0-based index `pos_0` is visible."""
        n = len(self.controller.record.seq)
        if n <= 0:
            return
        clamped = max(0, min(n - 1, int(pos_0)))
        target_line = clamped // max(1, self.residues_per_line)
        vbar = self.verticalScrollBar()
        vis = max(1, vbar.pageStep())
        if target_line < vbar.value() or target_line >= vbar.value() + vis:
            vbar.setValue(max(vbar.minimum(), min(vbar.maximum(), target_line - vis // 4)))

    def _sync_scrollbars(self) -> None:
        _f, _cw, ch = self._metrics()
        n = len(self.controller.record.seq)
        total_lines = max(1, (n + self.residues_per_line - 1) // self.residues_per_line)
        avg_line_h = self.ruler_h + ch + 32.0
        vis_lines = max(1, int(self.viewport().height() // avg_line_h))
        vbar = self.verticalScrollBar()
        vbar.setRange(0, max(0, total_lines - 1))
        vbar.setPageStep(vis_lines)

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._sync_scrollbars()

    def _xy_to_seq_idx(self, x: float, y: float) -> int:
        _f, cw, _ch = self._metrics()
        left_margin = 68.0
        block_gap = 10.0
        rel_x = max(0.0, x - left_margin)
        block_px = self.BLOCK_SIZE * cw + block_gap
        blk = int(rel_x // block_px)
        rem = rel_x - blk * block_px
        off = min(
            self.residues_per_line - 1,
            blk * self.BLOCK_SIZE + min(self.BLOCK_SIZE - 1, int(rem // cw)),
        )

        target_start = self.verticalScrollBar().value() * self.residues_per_line
        for y0, y1, s_i, _e_i in self._line_rects:
            if y0 <= y <= y1:
                target_start = s_i
                break
        else:
            if self._line_rects:
                if y < self._line_rects[0][0]:
                    target_start = self._line_rects[0][2]
                elif y > self._line_rects[-1][1]:
                    target_start = self._line_rects[-1][2]

        n = len(self.controller.record.seq)
        if n <= 0:
            return 0
        return max(0, min(n - 1, target_start + off))

    def paintEvent(self, _event) -> None:
        painter = QPainter(self.viewport())
        try:
            painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)
            vw, vh = self.viewport().width(), self.viewport().height()
            ui_theme = self.preferences.resolved_ui_theme()
            canvas_bg = QColor(ui_theme["canvas_bg"])
            painter.fillRect(0, 0, vw, vh, canvas_bg)

            seq_font, cw, ch = self._metrics()
            ui_font = QFont()
            ui_font.setPointSize(max(8, min(15, int(round(self.font_size * 0.85)))))
            ruler_font = QFont()
            ruler_font.setPointSize(max(7, min(13, int(round(self.font_size * 0.75)))))

            nuc_palette = self.preferences.resolved_nuc_colors()
            aa_palette = self.preferences.resolved_aa_colors()
            palette = aa_palette if self.controller.record.is_toggled_protein else nuc_palette

            default_pair = (canvas_bg, QPen(QColor(ui_theme["name_fg"])))
            style_cache: dict[str, tuple[QColor, QPen]] = {
                k.upper(): (QColor(bg), QPen(QColor(fg))) for k, (bg, fg) in palette.items()
            }
            sel_bg = QColor(ui_theme["block_sel_bg"])
            pos_pen = QPen(QColor(ui_theme["ruler_fg"]))
            ruler_pen = QPen(QColor(ui_theme["splitter_fg"]), 1)
            cursor_pen = QPen(QColor(ui_theme["header_fg"]), 2)
            ann_text_pen = QPen(QColor("#ffffff"))
            ann_color_cache: dict[str, QColor] = {}

            seq = self.controller.record.seq
            n = len(seq)
            rpl = self.residues_per_line
            scroll_line = self.verticalScrollBar().value()
            total_lines = max(1, (n + rpl - 1) // rpl)
            sel = self.controller.normalized_selection()

            left_margin = 68.0
            block_gap = 10.0

            def x_for_offset(off: int) -> float:
                return left_margin + off * cw + (off // self.BLOCK_SIZE) * block_gap

            self._line_rects = []
            self._ann_hit_rects = []
            ann_id_map = {id(a): idx for idx, a in enumerate(self.controller.record.annotations)}
            canvas_bg_hex = ui_theme["canvas_bg"]
            aa_fg_pens: dict[str, QPen] = {
                k.upper(): QPen(QColor(_choose_contrast_aa_hex(_bg, fg, canvas_bg_hex)))
                for k, (_bg, fg) in aa_palette.items()
            }
            stop_pen = QPen(QColor("#ff5252" if ui_theme["canvas_bg"].lower().startswith("#1") else "#c62828"))
            trans_font = QFont(self.preferences.font_family or "Courier New", max(7, self.font_size - 2), QFont.Weight.Bold)
            trans_row_h = max(12.0, ch * 0.72)
            ann_trans_tracks = (
                compute_annotated_translations(self.controller.record)
                if (self.show_annotated_translations and not self.controller.record.is_toggled_protein)
                else []
            )
            active_rf = (
                sorted(self.active_reading_frames)
                if not self.controller.record.is_toggled_protein
                else []
            )
            active_rev_rf = (
                sorted(self.active_rev_reading_frames)
                if not self.controller.record.is_toggled_protein
                else []
            )
            is_dark_canvas = canvas_bg.lightness() < 128
            cur_y = 8.0
            for line_idx in range(scroll_line, total_lines):
                if cur_y > vh:
                    break
                start_i = line_idx * rpl
                end_i = min(n, start_i + rpl)
                ruler_y = cur_y
                seq_y = cur_y + self.ruler_h

                # Numbered ruler & tick marks above sequence line
                if end_i > start_i:
                    rx0 = x_for_offset(0)
                    rx1 = x_for_offset(end_i - start_i - 1) + cw
                    painter.setPen(ruler_pen)
                    painter.drawLine(int(rx0), int(seq_y - 2), int(rx1), int(seq_y - 2))
                    painter.setFont(ruler_font)
                    for idx in range(start_i, end_i):
                        pos_1 = idx + 1
                        off = idx - start_i
                        tx = x_for_offset(off) + cw * 0.5
                        if pos_1 == 1 or pos_1 % 10 == 0 or idx == start_i:
                            painter.setPen(ruler_pen)
                            painter.drawLine(int(tx), int(seq_y - 6), int(tx), int(seq_y - 2))
                            painter.setPen(pos_pen)
                            painter.drawText(
                                QRectF(x_for_offset(off) - 4.0, ruler_y, cw * 4.5, self.ruler_h - 4.0),
                                Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                                str(pos_1),
                            )
                        elif pos_1 % 5 == 0:
                            painter.setPen(ruler_pen)
                            painter.drawLine(int(tx), int(seq_y - 4), int(tx), int(seq_y - 2))

                # Left 1-based position label
                painter.setFont(ui_font)
                painter.setPen(pos_pen)
                painter.drawText(
                    QRectF(4.0, seq_y, left_margin - 10.0, ch),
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
                    rect = QRectF(x0, seq_y, cw, ch)
                    painter.fillRect(rect, sel_bg if in_sel else bg_col)
                    painter.setPen(fg_pen)
                    painter.drawText(rect, Qt.AlignmentFlag.AlignCenter, base)

                    if idx == self.controller.cursor_pos:
                        if self.edit_mode == "overwrite":
                            ovr_fill = QColor(cursor_pen.color())
                            ovr_fill.setAlpha(45)
                            painter.fillRect(rect.adjusted(1, 1, -1, -1), ovr_fill)
                            painter.setPen(cursor_pen)
                            painter.drawRect(rect.adjusted(1, 1, -1, -1))
                        else:
                            painter.setPen(cursor_pen)
                            painter.drawLine(int(x0), int(seq_y), int(x0), int(seq_y + ch))

                if self.controller.cursor_pos == n and end_i == n:
                    end_x = x_for_offset(end_i - start_i)
                    end_rect = QRectF(end_x, seq_y, cw, ch)
                    if self.edit_mode == "overwrite":
                        ovr_fill = QColor(cursor_pen.color())
                        ovr_fill.setAlpha(45)
                        painter.fillRect(end_rect.adjusted(1, 1, -1, -1), ovr_fill)
                        painter.setPen(cursor_pen)
                        painter.drawRect(end_rect.adjusted(1, 1, -1, -1))
                    else:
                        painter.setPen(cursor_pen)
                        painter.drawLine(int(end_x), int(seq_y), int(end_x), int(seq_y + ch))

                # Stacked non-overlapping feature bars (with discontinuous exon blocks + dashed intron connector)
                placed = _pack_line_annotations(
                    self.controller.record.annotations, start_i, end_i, seq_len=n
                )
                trans_cur_y = seq_y + ch + 2.0
                # Optional selected forward reading-frame translation rows (+1, +2, +3) under sequence
                if active_rf and end_i > start_i:
                    for frame_i in active_rf:
                        painter.setFont(ruler_font)
                        painter.setPen(pos_pen)
                        painter.drawText(
                            QRectF(4.0, trans_cur_y, left_margin - 10.0, trans_row_h),
                            Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                            f"+{frame_i + 1}",
                        )
                        painter.setFont(trans_font)
                        # Find codons whose middle base (c0 + 1) lies in [start_i, end_i)
                        first_c0 = max(frame_i, ((start_i - 1 - frame_i) // 3) * 3 + frame_i)
                        if first_c0 < frame_i:
                            first_c0 = frame_i
                        for c0 in range(first_c0, min(n - 2, end_i), 3):
                            mid_idx = c0 + 1
                            if start_i <= mid_idx < end_i:
                                codon = (seq[c0] + seq[c0 + 1] + seq[c0 + 2]).upper().replace("U", "T")
                                if "-" in codon or "." in codon:
                                    continue
                                aa = CODON_TABLE.get(codon, "X")
                                off_m = mid_idx - start_i
                                xm = x_for_offset(off_m)
                                painter.setPen(stop_pen if aa == "*" else aa_fg_pens.get(aa, pos_pen))
                                painter.drawText(
                                    QRectF(xm, trans_cur_y, cw, trans_row_h),
                                    Qt.AlignmentFlag.AlignCenter,
                                    aa,
                                )
                        trans_cur_y += trans_row_h

                # Optional selected reverse-strand reading-frame translation rows (-1, -2, -3)
                if active_rev_rf and end_i > start_i and n >= 3:
                    for frame_i in active_rev_rf:
                        painter.setFont(ruler_font)
                        painter.setPen(pos_pen)
                        painter.drawText(
                            QRectF(4.0, trans_cur_y, left_margin - 10.0, trans_row_h),
                            Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                            f"-{frame_i + 1}",
                        )
                        painter.setFont(trans_font)
                        # Reverse-strand codons: p0 = n - 1 - frame_i - 3*k, p1 = p0 - 1, p2 = p0 - 2
                        max_p1 = n - 2 - frame_i
                        if max_p1 >= 1:
                            lo_p1 = max(1, start_i)
                            rem = (max_p1 - lo_p1) % 3
                            first_p1 = lo_p1 + rem
                            for p1 in range(first_p1, min(max_p1 + 1, end_i), 3):
                                p0 = p1 + 1
                                p2 = p1 - 1
                                codon_raw = (seq[p0] + seq[p1] + seq[p2]).upper()
                                if "-" in codon_raw or "." in codon_raw:
                                    continue
                                codon = codon_raw.translate(COMPLEMENT_MAP).replace("U", "T")
                                aa = CODON_TABLE.get(codon, "X")
                                xm = x_for_offset(p1 - start_i)
                                painter.setPen(stop_pen if aa == "*" else aa_fg_pens.get(aa, pos_pen))
                                painter.drawText(
                                    QRectF(xm, trans_cur_y, cw, trans_row_h),
                                    Qt.AlignmentFlag.AlignCenter,
                                    aa,
                                )
                        trans_cur_y += trans_row_h

                # Optional annotated CDS / ORF reading-frame translations
                if ann_trans_tracks and end_i > start_i:
                    for tr in ann_trans_tracks:
                        if not any(start_i <= p < end_i for p in tr.aa_by_pos):
                            continue
                        tr_col = QColor(tr.color)
                        if not is_dark_canvas and tr_col.lightness() > 155:
                            tr_col = tr_col.darker(200)
                        elif is_dark_canvas and tr_col.lightness() < 105:
                            tr_col = tr_col.lighter(180)
                        tr_pen = QPen(tr_col)
                        short_lbl = tr.label[:8] + ("…" if len(tr.label) > 8 else "")
                        painter.setFont(ruler_font)
                        painter.setPen(tr_pen)
                        painter.drawText(
                            QRectF(2.0, trans_cur_y, left_margin - 8.0, trans_row_h),
                            Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                            short_lbl,
                        )
                        painter.setFont(trans_font)
                        for idx in range(start_i, end_i):
                            aa = tr.aa_by_pos.get(idx)
                            if aa is not None:
                                x0 = x_for_offset(idx - start_i)
                                painter.setPen(stop_pen if aa == "*" else tr_pen)
                                painter.drawText(
                                    QRectF(x0, trans_cur_y, cw, trans_row_h),
                                    Qt.AlignmentFlag.AlignCenter,
                                    aa,
                                )
                        trans_cur_y += trans_row_h

                base_bar_y = trans_cur_y + 2.0
                for lane_idx, a_s, a_e, segs, ann in placed:
                    bar_y = base_bar_y + lane_idx * (self.lane_h + self.lane_gap)
                    col_key = ann.color or "#1565c0"
                    bar_col = ann_color_cache.get(col_key)
                    if bar_col is None:
                        bar_col = QColor(col_key)
                        ann_color_cache[col_key] = bar_col

                    # Dashed intron connector across full clipped span when feature has >1 segment
                    if len(segs) > 1:
                        conn_x0 = x_for_offset(a_s - start_i)
                        conn_x1 = x_for_offset(a_e - start_i) + cw
                        mid_y = int(round(bar_y + self.lane_h / 2.0))
                        painter.setPen(QPen(bar_col, 2.0, Qt.PenStyle.DashLine))
                        painter.drawLine(int(conn_x0), mid_y, int(conn_x1), mid_y)

                    # Draw each exon segment clipped to this line with directional arrow tips
                    feat_s0 = segs[0][0] - 1
                    feat_e0 = segs[-1][1] - 1
                    lbl_pen = QPen(QColor("#111111") if bar_col.lightness() > 165 else QColor("#ffffff"))
                    labeled = False
                    for seg_s_1, seg_e_1 in segs:
                        s_clip = max(start_i, seg_s_1 - 1)
                        e_clip = min(end_i - 1, seg_e_1 - 1)
                        if e_clip < s_clip:
                            continue
                        bx0 = x_for_offset(s_clip - start_i)
                        bx1 = x_for_offset(e_clip - start_i) + cw
                        w_bar = max(8.0, bx1 - bx0)
                        bar_rect = QRectF(bx0, bar_y, w_bar, self.lane_h)
                        mid_y = bar_y + self.lane_h / 2.0
                        tip_w = min(7.0, max(4.0, w_bar * 0.4))
                        pt_right = ann.strand == "+" and e_clip == feat_e0 and w_bar > tip_w
                        pt_left = ann.strand == "-" and s_clip == feat_s0 and w_bar > tip_w

                        if pt_right:
                            poly = QPolygonF([
                                QPointF(bx0, bar_y),
                                QPointF(bx0 + w_bar - tip_w, bar_y),
                                QPointF(bx0 + w_bar, mid_y),
                                QPointF(bx0 + w_bar - tip_w, bar_y + self.lane_h),
                                QPointF(bx0, bar_y + self.lane_h),
                            ])
                        elif pt_left:
                            poly = QPolygonF([
                                QPointF(bx0, mid_y),
                                QPointF(bx0 + tip_w, bar_y),
                                QPointF(bx0 + w_bar, bar_y),
                                QPointF(bx0 + w_bar, bar_y + self.lane_h),
                                QPointF(bx0 + tip_w, bar_y + self.lane_h),
                            ])
                        else:
                            poly = QPolygonF([
                                QPointF(bx0, bar_y),
                                QPointF(bx0 + w_bar, bar_y),
                                QPointF(bx0 + w_bar, bar_y + self.lane_h),
                                QPointF(bx0, bar_y + self.lane_h),
                            ])

                        painter.setBrush(bar_col)
                        painter.setPen(Qt.PenStyle.NoPen)
                        painter.drawPolygon(poly)
                        painter.setBrush(Qt.BrushStyle.NoBrush)

                        orig_idx = ann_id_map.get(id(ann))
                        if orig_idx is not None:
                            self._ann_hit_rects.append((bar_rect, orig_idx))
                        if not labeled:
                            painter.setFont(ruler_font)
                            painter.setPen(lbl_pen)
                            pad_l = (tip_w + 2.0) if pt_left else 3.0
                            pad_r = -(tip_w + 2.0) if pt_right else -2.0
                            painter.drawText(
                                bar_rect.adjusted(pad_l, 0, pad_r, 0),
                                Qt.AlignmentFlag.AlignVCenter,
                                ann.label,
                            )
                            labeled = True

                num_lanes = (max(p[0] for p in placed) + 1) if placed else 0
                extra_trans_h = max(0.0, trans_cur_y - (seq_y + ch + 2.0))
                line_total_h = (
                    self.ruler_h
                    + ch
                    + extra_trans_h
                    + num_lanes * (self.lane_h + self.lane_gap)
                    + (6.0 if num_lanes else 0.0)
                    + 14.0
                )
                self._line_rects.append((cur_y, cur_y + line_total_h, start_i, end_i))
                cur_y += line_total_h
        finally:
            painter.end()

    def _hit_test_annotation(self, x: float, y: float) -> int | None:
        for rect, ann_idx in reversed(self._ann_hit_rects):
            if rect.contains(x, y):
                return ann_idx
        return None

    def mouseDoubleClickEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            pos = event.position()
            ann_idx = self._hit_test_annotation(pos.x(), pos.y())
            if ann_idx is not None:
                self.annotation_double_clicked.emit(ann_idx)
                return
        super().mouseDoubleClickEvent(event)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        pos = event.position()
        if event.button() == Qt.MouseButton.RightButton:
            ann_idx = self._hit_test_annotation(pos.x(), pos.y())
            clicked_idx = self._xy_to_seq_idx(pos.x(), pos.y())
            gpos = event.globalPosition().toPoint()
            self.context_menu_requested.emit(gpos, ann_idx, clicked_idx)
            return
        if event.button() != Qt.MouseButton.LeftButton:
            return
        idx = self._xy_to_seq_idx(pos.x(), pos.y())
        mods = event.modifiers()
        if mods & Qt.KeyboardModifier.ShiftModifier:
            anchor = self._sel_anchor if self._sel_anchor is not None else self.controller.cursor_pos
            self._sel_anchor = anchor
            self.controller.cursor_pos = idx
            if idx < anchor:
                lo, hi = idx, anchor - 1
            elif idx > anchor:
                lo, hi = anchor, idx
            else:
                lo, hi = idx, idx
            self.controller.selection = (lo, hi)
            self.status_changed.emit(f"Selected {lo + 1}..{hi + 1} ({hi - lo + 1} residues)")
        else:
            self._sel_anchor = idx
            self.controller.cursor_pos = idx
            self.controller.selection = None
            self._dragging = True
            self.status_changed.emit(f"Cursor at 1-based position {idx + 1}")
        self.viewport().update()

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if not self._dragging or self._sel_anchor is None:
            return
        pos = event.position()
        idx = self._xy_to_seq_idx(pos.x(), pos.y())
        self.controller.cursor_pos = idx
        if idx < self._sel_anchor:
            lo, hi = idx, self._sel_anchor - 1
        elif idx > self._sel_anchor:
            lo, hi = self._sel_anchor, idx
        else:
            lo, hi = idx, idx
        self.controller.selection = (lo, hi)
        self.status_changed.emit(f"Selected {lo + 1}..{hi + 1} ({hi - lo + 1} residues)")
        self.viewport().update()

    def mouseReleaseEvent(self, _event: QMouseEvent) -> None:
        self._dragging = False

    def insert_text_with_feature_prompt(self, text: str, overwrite: bool = False) -> bool:
        """Insert text into sequence, prompting Split vs Extend if inserting into an annotated feature."""
        clean = "".join(ch for ch in (text or "") if not ch.isspace())
        if not clean:
            return False
        sel = self.controller.normalized_selection()
        mode = "extend"
        if not (overwrite and sel is None):
            ins_pos = sel[0] if sel is not None else max(0, min(self.controller.cursor_pos, len(self.controller.record.seq)))
            if sel is None:
                spanning = self.controller.annotations_spanning_insert_pos(ins_pos)
            else:
                lo, hi = sel
                n = len(self.controller.record.seq)
                spanning = [
                    idx
                    for idx, ann in enumerate(self.controller.record.annotations)
                    if any(s <= lo and e > hi + 1 for s, e in ann.resolved_segments(n))
                ]
            if spanning:
                names = ", ".join(self.controller.record.annotations[i].label for i in spanning[:4])
                if len(spanning) > 4:
                    names += f" (+{len(spanning) - 4} more)"
                box = QMessageBox(self)
                box.setWindowTitle("Inserting Into Annotated Feature")
                box.setIcon(QMessageBox.Icon.Question)
                box.setText(
                    f"You are inserting {len(clean)} base(s) inside annotated feature(s): {names}."
                )
                box.setInformativeText(
                    "Do you want to split the feature into two halves separated by the inserted sequence, "
                    "or extend the feature to include the inserted bases?"
                )
                split_btn = box.addButton("Split Feature", QMessageBox.ButtonRole.AcceptRole)
                extend_btn = box.addButton("Extend Feature", QMessageBox.ButtonRole.ActionRole)
                cancel_btn = box.addButton(QMessageBox.StandardButton.Cancel)
                box.setDefaultButton(extend_btn)
                box.exec()
                clicked = box.clickedButton()
                if clicked == cancel_btn:
                    return False
                mode = "split" if clicked == split_btn else "extend"
        return self.controller.insert_text(clean, overwrite=overwrite, interior_feature_mode=mode)

    def keyPressEvent(self, event: QKeyEvent) -> None:
        key = event.key()
        mods = event.modifiers()
        ctrl = bool(mods & Qt.KeyboardModifier.ControlModifier)
        shift = bool(mods & Qt.KeyboardModifier.ShiftModifier)
        n = len(self.controller.record.seq)

        if ctrl and key == Qt.Key.Key_Home:
            self.select_to_beginning()
            return
        if ctrl and key == Qt.Key.Key_End:
            self.select_to_end()
            return
        if ctrl and key == Qt.Key.Key_A:
            if n > 0:
                self._sel_anchor = 0
                self.controller.selection = (0, n - 1)
                self.controller.cursor_pos = n - 1
                self.status_changed.emit(f"Selected all {n} residues")
                self.viewport().update()
            return
        if ctrl and key == Qt.Key.Key_C:
            txt = self.controller.copy_selection_text()
            if txt:
                QApplication.clipboard().setText(txt)
                self.status_changed.emit(f"Copied {len(txt)} residue(s)")
            return
        if ctrl and key == Qt.Key.Key_X:
            txt = self.controller.cut_selection_text()
            if txt:
                QApplication.clipboard().setText(txt)
                self._sync_scrollbars()
                self.viewport().update()
                self.status_changed.emit(f"Cut {len(txt)} residue(s)")
            return
        if ctrl and key == Qt.Key.Key_V:
            raw = QApplication.clipboard().text()
            if raw and self.insert_text_with_feature_prompt(raw, overwrite=(self.edit_mode == "overwrite")):
                self._sync_scrollbars()
                self.viewport().update()
            return
        if ctrl and key == Qt.Key.Key_Z:
            if self.controller.undo():
                self._sync_scrollbars()
                self.viewport().update()
            return
        if ctrl and key == Qt.Key.Key_Y:
            if self.controller.redo():
                self._sync_scrollbars()
                self.viewport().update()
            return

        if key in (Qt.Key.Key_Left, Qt.Key.Key_Right, Qt.Key.Key_Up, Qt.Key.Key_Down):
            old_pos = self.controller.cursor_pos
            if key == Qt.Key.Key_Left:
                new_pos = max(0, old_pos - 1)
            elif key == Qt.Key.Key_Right:
                new_pos = min(max(0, n - 1 if shift else n), old_pos + 1)
            elif key == Qt.Key.Key_Up:
                new_pos = max(0, old_pos - self.residues_per_line)
            else:
                new_pos = min(max(0, n - 1 if shift else n), old_pos + self.residues_per_line)

            if shift and n > 0:
                if self._sel_anchor is None or self.controller.selection is None:
                    self._sel_anchor = min(n, old_pos)
                self.controller.cursor_pos = min(n - 1, new_pos)
                cur_p = self.controller.cursor_pos
                if cur_p < self._sel_anchor:
                    lo, hi = cur_p, self._sel_anchor - 1
                    self.controller.selection = (lo, hi)
                    self.status_changed.emit(f"Selected {lo + 1}..{hi + 1} ({hi - lo + 1} residues)")
                elif cur_p > self._sel_anchor:
                    lo, hi = self._sel_anchor, cur_p
                    self.controller.selection = (lo, hi)
                    self.status_changed.emit(f"Selected {lo + 1}..{hi + 1} ({hi - lo + 1} residues)")
                else:
                    self.controller.selection = None
                    self.status_changed.emit(f"Cursor at 1-based position {cur_p + 1}")
            else:
                self._sel_anchor = new_pos
                self.controller.cursor_pos = new_pos
                self.controller.selection = None
                self.status_changed.emit(f"Cursor at 1-based position {new_pos + 1}")
        elif key == Qt.Key.Key_Backspace:
            self.controller.delete_selection_or_char(backspace=True)
        elif key == Qt.Key.Key_Delete:
            self.controller.delete_selection_or_char(backspace=False)
        elif key == Qt.Key.Key_Insert:
            next_mode = "overwrite" if self.edit_mode == "insert" else "insert"
            self.set_edit_mode(next_mode)
            self.status_changed.emit(f"Edit mode: {next_mode.title()}")
            return
        else:
            txt = event.text()
            if txt and len(txt) == 1 and (txt.isalpha() or txt in "-.*"):
                self.insert_text_with_feature_prompt(txt.upper(), overwrite=(self.edit_mode == "overwrite"))
            else:
                super().keyPressEvent(event)
                return
        self._sync_scrollbars()
        self.viewport().update()

class QtAnnotationDialog(QDialog):
    """Modal dialog for creating or editing a SequenceAnnotation feature."""

    def __init__(
        self,
        seq_len: int,
        initial: SequenceAnnotation | None = None,
        default_start: int = 1,
        default_end: int = 10,
        parent=None,
    ):
        super().__init__(parent)
        self.seq_len = max(1, seq_len)
        self.result_annotation: SequenceAnnotation | None = None
        self._color_hex = initial.color if (initial and initial.color) else ANNOTATION_COLOR_PALETTE[0]

        self.setWindowTitle("Edit Feature Annotation" if initial else "Add Feature Annotation")
        self.resize(440, 340)

        root = QVBoxLayout(self)
        form = QFormLayout()

        self.label_ed = QLineEdit(initial.label if initial else "Feature", self)
        form.addRow("Short Label:", self.label_ed)

        self.name_ed = QLineEdit(initial.name if initial else "Feature", self)
        form.addRow("Full Name:", self.name_ed)

        self.cat_cb = QComboBox(self)
        self.cat_cb.setEditable(True)
        self.cat_cb.addItems(["CDS", "ORF", "Promoter", "Terminator", "Primer", "Origin", "Resistance", "Exon", "Intron", "Misc"])
        self.cat_cb.setCurrentText(initial.category if initial else "CDS")
        self.cat_cb.currentTextChanged.connect(self._on_category_changed)
        form.addRow("Category:", self.cat_cb)

        self.strand_cb = QComboBox(self)
        self.strand_cb.addItems(["+", "-", "*"])
        if initial is None:
            self.strand_cb.setCurrentText("+")
        elif initial.strand in ("+", "-"):
            self.strand_cb.setCurrentText(initial.strand)
        else:
            self.strand_cb.setCurrentText("*")
        form.addRow("Strand (+, -, * none):", self.strand_cb)

        coord_row = QHBoxLayout()
        self.start_sb = QSpinBox(self)
        self.start_sb.setRange(1, self.seq_len)
        self.start_sb.setValue(max(1, min(self.seq_len, initial.start if initial else default_start)))
        self.end_sb = QSpinBox(self)
        self.end_sb.setRange(1, self.seq_len)
        self.end_sb.setValue(max(1, min(self.seq_len, initial.end if initial else default_end)))
        coord_row.addWidget(QLabel("Start:", self))
        coord_row.addWidget(self.start_sb)
        coord_row.addWidget(QLabel("End:", self))
        coord_row.addWidget(self.end_sb)
        form.addRow("Coordinates (1-based):", coord_row)

        col_row = QHBoxLayout()
        self.color_ed = QLineEdit(self._color_hex, self)
        self.color_ed.setMaximumWidth(110)
        pick_btn = QPushButton("Pick Color...", self)
        pick_btn.clicked.connect(self._pick_color)
        col_row.addWidget(self.color_ed)
        col_row.addWidget(pick_btn)
        col_row.addStretch(1)
        form.addRow("Color:", col_row)

        self.notes_ed = QLineEdit(initial.notes if initial else "", self)
        form.addRow("Notes:", self.notes_ed)

        root.addLayout(form)

        bar = QHBoxLayout()
        bar.addStretch(1)
        ok_btn = QPushButton("Save Feature", self)
        ok_btn.setDefault(True)
        ok_btn.clicked.connect(self._on_ok)
        bar.addWidget(ok_btn)
        cancel_btn = QPushButton("Cancel", self)
        cancel_btn.clicked.connect(self.reject)
        bar.addWidget(cancel_btn)
        root.addLayout(bar)

    def _on_category_changed(self, cat: str) -> None:
        cats = ["CDS", "ORF", "Promoter", "Terminator", "Primer", "Origin", "Resistance", "Exon", "Intron", "Misc"]
        if cat in cats:
            self._color_hex = ANNOTATION_COLOR_PALETTE[cats.index(cat) % len(ANNOTATION_COLOR_PALETTE)]
            self.color_ed.setText(self._color_hex)

    def _pick_color(self) -> None:
        col = QColorDialog.getColor(QColor(self.color_ed.text().strip() or "#1565c0"), self, "Select Feature Color")
        if col.isValid():
            self._color_hex = col.name()
            self.color_ed.setText(self._color_hex)

    def _on_ok(self) -> None:
        lbl = self.label_ed.text().strip()
        if not lbl:
            QMessageBox.warning(self, "Missing Label", "Feature label cannot be empty.")
            return
        s1 = int(self.start_sb.value())
        e1 = int(self.end_sb.value())
        if e1 < s1:
            s1, e1 = e1, s1
        self.result_annotation = SequenceAnnotation(
            label=lbl,
            name=self.name_ed.text().strip() or lbl,
            start=s1,
            end=e1,
            category=self.cat_cb.currentText().strip() or "Misc",
            color=self.color_ed.text().strip() or "#1565c0",
            strand=(self.strand_cb.currentText() if self.strand_cb.currentText() in ("+", "-") else None),
            segments=[(s1, e1)],
            notes=self.notes_ed.text().strip(),
        )
        self.accept()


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
        self.canvas.context_menu_requested.connect(self._show_context_menu)
        self.canvas.annotation_double_clicked.connect(self.edit_annotation_at)
        self.canvas.edit_mode_changed.connect(self._sync_edit_mode_combo)

        self._icon_actions: list[tuple[str, QAction]] = []
        self._build_toolbar()
        self.setWindowTitle(f"PyBioEdit (Qt) — Sequence Editor: {self.controller.record.name}")
        self.resize(980, 640)
        self.statusBar().showMessage(
            f"{self.controller.record.name} ({len(self.controller.record.seq)} residues, "
            f"{len(self.controller.record.annotations)} annotation(s))"
        )

    def _theme_icon(self, key: str):
        return get_qicon(key, theme_name=self.preferences.ui_theme)

    def _track_action(self, key: str, act: QAction) -> QAction:
        self._icon_actions.append((key, act))
        return act

    def refresh_icons(self, preferences: UserPreferences | None = None) -> None:
        if preferences is not None:
            self.preferences = preferences
            self.canvas.preferences = preferences
        for key, act in self._icon_actions:
            act.setIcon(self._theme_icon(key))
        self.canvas.viewport().update()

    def _build_toolbar(self) -> None:
        tb = QToolBar("Sequence Editor Toolbar", self)
        tb.setIconSize(QSize(18, 18))
        self.addToolBar(tb)

        apply_act = QAction(self._theme_icon("file.save"), "Apply & Close", self)
        apply_act.triggered.connect(self.apply_and_close)
        tb.addAction(self._track_action("file.save", apply_act))

        tb.addSeparator()
        self.name_edit = QLineEdit(self.controller.record.name, tb)
        self.name_edit.setMaximumWidth(200)
        self.name_edit.textChanged.connect(self._on_name_changed)
        tb.addWidget(self.name_edit)

        tb.addSeparator()
        self.edit_mode_combo = QComboBox(tb)
        self.edit_mode_combo.addItems(["Insert", "Overwrite"])
        self.edit_mode_combo.currentTextChanged.connect(self._on_edit_mode_changed)
        tb.addWidget(self.edit_mode_combo)

        tb.addSeparator()
        for key, label, slot in (
            ("edit.undo", "Undo", self._undo),
            ("edit.redo", "Redo", self._redo),
            ("edit.cut", "Cut", self._cut),
            ("edit.copy", "Copy", self._copy),
            ("edit.paste", "Paste", self._paste),
        ):
            act = QAction(self._theme_icon(key), label, self)
            act.triggered.connect(slot)
            tb.addAction(self._track_action(key, act))

        tb.addSeparator()
        find_act = QAction(self._theme_icon("edit.find"), "Find Motif...", self)
        find_act.setShortcut(QKeySequence("Ctrl+F"))
        find_act.triggered.connect(self._find_motif)
        tb.addAction(self._track_action("edit.find", find_act))

        add_f = QAction(self._theme_icon("seq.features"), "Add Feature...", self)
        add_f.triggered.connect(self.add_feature_dialog)
        tb.addAction(self._track_action("seq.features", add_f))

        edit_f = QAction(self._theme_icon("seq.edit"), "Edit Feature...", self)
        edit_f.triggered.connect(self.edit_feature_dialog)
        tb.addAction(self._track_action("seq.edit", edit_f))

        del_f = QAction(self._theme_icon("edit.delete"), "Delete Feature...", self)
        del_f.triggered.connect(self.delete_feature_dialog)
        tb.addAction(self._track_action("edit.delete", del_f))

        map_act = QAction(self._theme_icon("seq.map"), "Plasmid / Feature Map", self)
        map_act.triggered.connect(self._open_plasmid_map)
        tb.addAction(self._track_action("seq.map", map_act))

        pcr_act = QAction(self._theme_icon("seq.primers"), "Virtual PCR...", self)
        pcr_act.triggered.connect(self._open_virtual_pcr)
        tb.addAction(self._track_action("seq.primers", pcr_act))

        exp_act = QAction(self._theme_icon("file.export"), "Export Graphic (SVG/PDF/PNG)...", self)
        exp_act.triggered.connect(self._open_print_export)
        tb.addAction(self._track_action("file.export", exp_act))

        tb.addSeparator()
        zi = QAction(self._theme_icon("view.zoom_in"), "Zoom In", self)
        zi.triggered.connect(lambda: self.canvas.zoom(2))
        tb.addAction(self._track_action("view.zoom_in", zi))
        zo = QAction(self._theme_icon("view.zoom_out"), "Zoom Out", self)
        zo.triggered.connect(lambda: self.canvas.zoom(-2))
        tb.addAction(self._track_action("view.zoom_out", zo))

        tb.addSeparator()
        self.show_frames_act = QAction("Show Frames", self)
        self.show_frames_act.setCheckable(True)
        self.show_frames_act.setChecked(False)
        self.show_frames_act.setEnabled(not self.controller.record.is_toggled_protein)
        self.show_frames_act.setToolTip("Show or hide reading-frame translation controls")
        tb.addAction(self.show_frames_act)

        # Collapsible sub-toolbar for reading frames & CDS/ORF translation (hidden by default)
        self.addToolBarBreak()
        self.frames_toolbar = QToolBar("Reading Frames", self)
        self.frames_toolbar.setIconSize(QSize(16, 16))
        self.frames_toolbar.setMovable(False)
        self.addToolBar(self.frames_toolbar)
        self.frames_toolbar.setVisible(False)

        self.show_frames_act.toggled.connect(self.frames_toolbar.setVisible)
        self.frames_toolbar.visibilityChanged.connect(self._sync_show_frames_action)

        self.frames_toolbar.addWidget(QLabel(" Reading Frames: ", self.frames_toolbar))
        self.rf_checkboxes: dict[int, QCheckBox] = {}
        for frame_idx, lbl in ((0, "+1"), (1, "+2"), (2, "+3")):
            chk = QCheckBox(lbl, self.frames_toolbar)
            chk.setChecked(False)
            chk.setEnabled(not self.controller.record.is_toggled_protein)
            chk.toggled.connect(
                lambda checked, f=frame_idx: self.canvas.set_reading_frame_enabled(f, checked)
            )
            self.rf_checkboxes[frame_idx] = chk
            self.frames_toolbar.addWidget(chk)

        self.frames_toolbar.addSeparator()
        self.rev_rf_checkboxes: dict[int, QCheckBox] = {}
        for frame_idx, lbl in ((0, "-1"), (1, "-2"), (2, "-3")):
            chk = QCheckBox(lbl, self.frames_toolbar)
            chk.setChecked(False)
            chk.setEnabled(not self.controller.record.is_toggled_protein)
            chk.toggled.connect(
                lambda checked, f=frame_idx: self.canvas.set_rev_reading_frame_enabled(f, checked)
            )
            self.rev_rf_checkboxes[frame_idx] = chk
            self.frames_toolbar.addWidget(chk)

        self.frames_toolbar.addSeparator()
        self.show_ann_trans_chk = QCheckBox("Translate CDS/ORF", self.frames_toolbar)
        self.show_ann_trans_chk.setChecked(False)
        self.show_ann_trans_chk.setEnabled(not self.controller.record.is_toggled_protein)
        self.show_ann_trans_chk.toggled.connect(self.canvas.set_show_annotated_translations)
        self.frames_toolbar.addWidget(self.show_ann_trans_chk)

    def _sync_show_frames_action(self, visible: bool) -> None:
        if hasattr(self, "show_frames_act"):
            self.show_frames_act.blockSignals(True)
            self.show_frames_act.setChecked(bool(visible))
            self.show_frames_act.blockSignals(False)

    def _set_all_forward_frames(self, enabled: bool) -> None:
        for chk in self.rf_checkboxes.values():
            chk.setChecked(bool(enabled))

    def _set_all_reverse_frames(self, enabled: bool) -> None:
        for chk in self.rev_rf_checkboxes.values():
            chk.setChecked(bool(enabled))

    def _hide_all_frames(self) -> None:
        self._set_all_forward_frames(False)
        self._set_all_reverse_frames(False)
        self.show_ann_trans_chk.setChecked(False)

    def _on_edit_mode_changed(self, val: str) -> None:
        self.canvas.set_edit_mode(val.lower())

    def _sync_edit_mode_combo(self, mode: str) -> None:
        if hasattr(self, 'edit_mode_combo'):
            self.edit_mode_combo.blockSignals(True)
            self.edit_mode_combo.setCurrentText('Overwrite' if mode == 'overwrite' else 'Insert')
            self.edit_mode_combo.blockSignals(False)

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
        if raw and self.canvas.insert_text_with_feature_prompt(raw, overwrite=(self.canvas.edit_mode == "overwrite")):
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()

    def _find_motif(self) -> None:
        from .find_dialog import QtFindDialog

        if not hasattr(self, "_find_dialog") or self._find_dialog is None:
            def _on_nav(match, idx: int, total: int) -> None:
                self.controller.cursor_pos = match.col_start
                self.controller.selection = (match.col_start, match.col_end)
                self.canvas.ensure_pos_visible(match.col_start)
                self.canvas.viewport().update()
                self.statusBar().showMessage(
                    f"Match {idx + 1}/{total} ({match.strand} strand) at "
                    f"{match.col_start + 1}..{match.col_end + 1}"
                )

            self._find_dialog = QtFindDialog(
                get_records=lambda: [self.controller.record],
                get_selected_indices=lambda: [0],
                get_seq_type=lambda: "AA" if self.controller.record.is_toggled_protein else self.seq_type,
                on_navigate=_on_nav,
                allow_scope_toggle=False,
                title=f"Find in {self.controller.record.name}",
                parent=self,
            )

        prefill = self.controller.copy_selection_text()
        if len(prefill) > 120:
            prefill = ""
        self._find_dialog.open_with_query(prefill)

    def _delete_selection(self) -> None:
        if self.controller.delete_selection_or_char(backspace=False):
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()

    def _select_all(self) -> None:
        n = len(self.controller.record.seq)
        if n > 0:
            self.canvas._sel_anchor = 0
            self.controller.selection = (0, n - 1)
            self.controller.cursor_pos = n - 1
            self.statusBar().showMessage(f"Selected all {n} residues")
            self.canvas.viewport().update()

    def select_feature_sequence(self, ann_index: int) -> None:
        anns = self.controller.record.annotations
        n = len(self.controller.record.seq)
        if not (0 <= ann_index < len(anns)) or n <= 0:
            return
        ann = anns[ann_index]
        segs = ann.resolved_segments(n)
        if segs:
            s0 = max(0, min(n - 1, segs[0][0] - 1))
            s1 = max(s0, min(n - 1, segs[-1][1] - 1))
        else:
            s0 = max(0, min(n - 1, ann.start - 1))
            s1 = max(s0, min(n - 1, ann.end - 1))
        self.canvas._sel_anchor = s0
        self.controller.selection = (s0, s1)
        self.controller.cursor_pos = s1
        self.statusBar().showMessage(f"Selected feature '{ann.label}' ({s0 + 1}..{s1 + 1})")
        self.canvas.viewport().update()

    def add_feature_at(self, start_1: int, end_1: int) -> None:
        seq_len = max(1, len(self.controller.record.seq))
        s1 = max(1, min(seq_len, start_1))
        e1 = max(s1, min(seq_len, end_1))
        dlg = QtAnnotationDialog(seq_len, default_start=s1, default_end=e1, parent=self)
        if dlg.exec() == QtAnnotationDialog.DialogCode.Accepted and dlg.result_annotation is not None:
            self.controller.add_annotation(dlg.result_annotation)
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()
            self.statusBar().showMessage(f"Added feature '{dlg.result_annotation.label}'")

    def edit_annotation_at(self, ann_index: int) -> None:
        anns = self.controller.record.annotations
        if not (0 <= ann_index < len(anns)):
            return
        ann = anns[ann_index]
        dlg = QtAnnotationDialog(max(1, len(self.controller.record.seq)), initial=ann, parent=self)
        if dlg.exec() == QtAnnotationDialog.DialogCode.Accepted and dlg.result_annotation is not None:
            self.controller.update_annotation(ann_index, dlg.result_annotation)
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()
            self.statusBar().showMessage(f"Updated feature '{dlg.result_annotation.label}'")

    def delete_annotation_at(self, ann_index: int) -> None:
        anns = self.controller.record.annotations
        if not (0 <= ann_index < len(anns)):
            return
        lbl = anns[ann_index].label
        if self.controller.delete_annotation(ann_index):
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()
            self.statusBar().showMessage(f"Deleted feature '{lbl}'")

    def _build_context_menu(self, ann_idx: int | None, clicked_idx: int) -> QMenu:
        menu = QMenu(self)
        sel = self.controller.normalized_selection()
        seq_len = max(1, len(self.controller.record.seq))

        if sel is not None:
            s0, s1 = sel
            menu.addAction(
                f"Add Feature ({s0 + 1}..{s1 + 1})...",
                lambda a=s0 + 1, b=s1 + 1: self.add_feature_at(a, b),
            )
        else:
            pos_1 = max(1, min(seq_len, clicked_idx + 1))
            menu.addAction(
                "Add Feature...",
                lambda p=pos_1: self.add_feature_at(p, min(seq_len, p + 19)),
            )

        anns = self.controller.record.annotations
        if ann_idx is not None and 0 <= ann_idx < len(anns):
            ann = anns[ann_idx]
            menu.addSeparator()
            menu.addAction(
                f"Select Feature Sequence '{ann.label}'",
                lambda idx=ann_idx: self.select_feature_sequence(idx),
            )
            menu.addAction(
                f"Edit Feature '{ann.label}'...",
                lambda idx=ann_idx: self.edit_annotation_at(idx),
            )
            menu.addAction(
                f"Delete Feature '{ann.label}'",
                lambda idx=ann_idx: self.delete_annotation_at(idx),
            )
        elif anns:
            menu.addAction("Edit Feature...", self.edit_feature_dialog)
            menu.addAction("Delete Feature...", self.delete_feature_dialog)

        menu.addSeparator()
        menu.addAction("Cut", self._cut)
        menu.addAction("Copy", self._copy)
        menu.addAction("Paste", self._paste)
        menu.addAction("Delete", self._delete_selection)
        menu.addAction("Select All", self._select_all)
        menu.addAction("Select to Beginning (Ctrl+Home)", self.canvas.select_to_beginning)
        menu.addAction("Select to End (Ctrl+End)", self.canvas.select_to_end)
        if not self.controller.record.is_toggled_protein:
            menu.addSeparator()
            frames_menu = menu.addMenu("Show Frames")
            for frame_idx, lbl in ((0, "+1"), (1, "+2"), (2, "+3")):
                act = frames_menu.addAction(f"Frame {lbl}")
                act.setCheckable(True)
                act.setChecked(frame_idx in self.canvas.active_reading_frames)
                act.toggled.connect(
                    lambda checked, f=frame_idx: self.rf_checkboxes[f].setChecked(checked)
                )
            frames_menu.addSeparator()
            for frame_idx, lbl in ((0, "-1"), (1, "-2"), (2, "-3")):
                act = frames_menu.addAction(f"Frame {lbl}")
                act.setCheckable(True)
                act.setChecked(frame_idx in self.canvas.active_rev_reading_frames)
                act.toggled.connect(
                    lambda checked, f=frame_idx: self.rev_rf_checkboxes[f].setChecked(checked)
                )
            frames_menu.addSeparator()
            act_cds = frames_menu.addAction("Translate CDS/ORF")
            act_cds.setCheckable(True)
            act_cds.setChecked(self.canvas.show_annotated_translations)
            act_cds.toggled.connect(self.show_ann_trans_chk.setChecked)
            frames_menu.addSeparator()
            frames_menu.addAction("All Forward (+1, +2, +3)", lambda: self._set_all_forward_frames(True))
            frames_menu.addAction("All Reverse (-1, -2, -3)", lambda: self._set_all_reverse_frames(True))
            frames_menu.addAction("Hide All Frames", self._hide_all_frames)
            frames_menu.addSeparator()
            act_bar = frames_menu.addAction("Show Frames Toolbar")
            act_bar.setCheckable(True)
            act_bar.setChecked(self.frames_toolbar.isVisible())
            act_bar.toggled.connect(self.show_frames_act.setChecked)

        menu.addSeparator()
        menu.addAction("Undo", self._undo)
        menu.addAction("Redo", self._redo)
        return menu

    def _show_context_menu(self, global_pos: QPoint, ann_idx: int | None, clicked_idx: int) -> None:
        menu = self._build_context_menu(ann_idx, clicked_idx)
        menu.exec(global_pos)

    def add_feature_dialog(self) -> None:
        sel = self.controller.normalized_selection()
        seq_len = max(1, len(self.controller.record.seq))
        s1 = (sel[0] + 1) if sel else max(1, min(seq_len, self.controller.cursor_pos + 1))
        e1 = (sel[1] + 1) if sel else min(seq_len, s1 + 19)
        dlg = QtAnnotationDialog(seq_len, default_start=s1, default_end=e1, parent=self)
        if dlg.exec() == QtAnnotationDialog.DialogCode.Accepted and dlg.result_annotation is not None:
            self.controller.add_annotation(dlg.result_annotation)
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()
            self.statusBar().showMessage(f"Added feature '{dlg.result_annotation.label}'")

    def _pick_annotation_index(self, title: str) -> int | None:
        anns = self.controller.record.annotations
        if not anns:
            QMessageBox.information(self, title, "This sequence has no annotations.")
            return None
        items = [f"{i + 1}: {a.label} ({a.category}, {a.start}..{a.end})" for i, a in enumerate(anns)]
        chosen, ok = QInputDialog.getItem(self, title, "Select feature:", items, 0, False)
        if not ok or not chosen:
            return None
        return items.index(chosen)

    def edit_feature_dialog(self) -> None:
        idx = self._pick_annotation_index("Edit Feature")
        if idx is None:
            return
        ann = self.controller.record.annotations[idx]
        dlg = QtAnnotationDialog(max(1, len(self.controller.record.seq)), initial=ann, parent=self)
        if dlg.exec() == QtAnnotationDialog.DialogCode.Accepted and dlg.result_annotation is not None:
            self.controller.update_annotation(idx, dlg.result_annotation)
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()
            self.statusBar().showMessage(f"Updated feature '{dlg.result_annotation.label}'")

    def delete_feature_dialog(self) -> None:
        idx = self._pick_annotation_index("Delete Feature")
        if idx is None:
            return
        lbl = self.controller.record.annotations[idx].label
        if self.controller.delete_annotation(idx):
            self.canvas._sync_scrollbars()
            self.canvas.viewport().update()
            self.statusBar().showMessage(f"Deleted feature '{lbl}'")

    def _open_plasmid_map(self) -> None:
        from .plasmid_map_window import QtPlasmidMapWindow

        win = QtPlasmidMapWindow(self.controller.record, parent=self)
        win.show()
        self._map_win = win

    def _open_virtual_pcr(self) -> None:
        from .pcr_window import QtVirtualPcrWindow

        open_recs: list[SequenceRecord] = [self.controller.record]
        seen = {(self.controller.record.name, self.controller.record.ungapped_sequence_str)}
        on_open = None
        p = self.parent()
        while p is not None:
            if hasattr(p, "open_records_or_reuse"):
                on_open = lambda recs, title, _p=p: _p.open_records_or_reuse(recs, current_file=title)
                break
            p = p.parent()
        app = QApplication.instance()
        if app is not None:
            for w in app.topLevelWidgets():
                ctrl = getattr(w, "controller", None)
                recs = getattr(ctrl, "records", None)
                if isinstance(recs, list):
                    for rec in recs:
                        sig = (rec.name, rec.ungapped_sequence_str)
                        if sig not in seen:
                            seen.add(sig)
                            open_recs.append(rec)
        win = QtVirtualPcrWindow(
            records=[self.controller.record],
            open_window_records=open_recs,
            initial_record_idx=0,
            on_open_records=on_open,
            preferences=self.preferences,
            parent=self,
        )
        win.show()
        self._pcr_win = win

    def _open_print_export(self) -> None:
        from .sequence_print_window import QtSequencePrintExportWindow

        dlg = QtSequencePrintExportWindow(self.controller.record, parent=self)
        dlg.show()
        self._print_dlg = dlg

    def apply_and_close(self) -> None:
        if self._on_apply is not None:
            self._on_apply(self.controller.record.clone())
        self.controller.mark_clean()
        self.close()

    def closeEvent(self, event) -> None:
        if getattr(self.controller, "is_dirty", False):
            reply = QMessageBox.warning(
                self,
                "Unsaved Changes",
                f"Sequence '{self.controller.record.name}' has unsaved changes. Save before closing?",
                QMessageBox.StandardButton.Save
                | QMessageBox.StandardButton.Ignore
                | QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Save,
            )
            if reply == QMessageBox.StandardButton.Save:
                if self._on_apply is not None:
                    self._on_apply(self.controller.record.clone())
                self.controller.mark_clean()
                event.accept()
            elif reply == QMessageBox.StandardButton.Ignore:
                event.accept()
            else:
                event.ignore()
            return
        super().closeEvent(event)
