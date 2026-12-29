"""PySide6 5-tab Primer3 Options Dialog matching the Tkinter Primer3Plus layout."""

from __future__ import annotations

from typing import Any, Callable

from PySide6.QtCore import QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QKeyEvent, QMouseEvent, QPainter, QPen
from PySide6.QtWidgets import (
    QAbstractScrollArea,
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMenu,
    QListWidget,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from ..config.preferences import UserPreferences, load_preferences
from ..models import SequenceAnnotation, SequenceRecord
from .icons import is_dark_ui_theme
from ..tools.base import ToolJobSpec
from ..tools.primer3_config import Primer3Config, sanitize_dna_seq
from .seq_editor_window import _pack_line_annotations


class _QtReadOnlySequenceSelector(QAbstractScrollArea):
    """Interactive read-only sequence canvas with stacked feature tracks, drag selection, and region overlays."""

    BLOCK_SIZE = 10
    RESIDUES_PER_LINE = 60

    def __init__(
        self,
        record: SequenceRecord,
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.record = record
        self.preferences = preferences or load_preferences()
        self._seq_str = sanitize_dna_seq(record.ungapped_sequence_str)
        self._targets: list[tuple[int, int]] = []
        self._excluded: list[tuple[int, int]] = []
        self._included: list[tuple[int, int]] = []
        self._sel_anchor: int | None = None
        self._sel_range: tuple[int, int] | None = None  # 0-based inclusive
        self._cursor_idx: int = 0
        self._dragging = False
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.lane_h: float = 13.0
        self.lane_gap: float = 2.0
        self._line_rects: list[tuple[float, float, int, int]] = []
        self._ann_hit_rects: list[tuple[QRectF, SequenceAnnotation]] = []
        self.setMinimumHeight(180)
        self._sync_scrollbars()

    def set_record(self, record: SequenceRecord) -> None:
        self.record = record
        self._seq_str = sanitize_dna_seq(record.ungapped_sequence_str)
        self._sel_anchor = None
        self._sel_range = None
        self._sync_scrollbars()
        self.viewport().update()

    def set_region_overlays(
        self,
        targets: list[tuple[int, int]],
        excluded: list[tuple[int, int]],
        included: list[tuple[int, int]],
    ) -> None:
        self._targets = list(targets)
        self._excluded = list(excluded)
        self._included = list(included)
        self.viewport().update()

    def get_selected_1based_range(self) -> tuple[int, int] | None:
        if self._sel_range is None:
            return None
        lo, hi = self._sel_range
        return (lo + 1, hi + 1)

    def _metrics(self) -> tuple[QFont, float, float, float]:
        font = QFont("Courier New", 9, QFont.Weight.Bold)
        fm = QFontMetricsF(font)
        cw = max(8.5, fm.horizontalAdvance("W") + 2.0)
        ch = max(16.0, fm.height() + 4.0)
        line_h = ch + 8.0
        return font, cw, ch, line_h

    def _line_height(self, line_idx: int, ch: float) -> float:
        n = len(self._seq_str)
        start_i = line_idx * self.RESIDUES_PER_LINE
        end_i = min(n, start_i + self.RESIDUES_PER_LINE)
        if self.record.annotations and end_i > start_i:
            placed = _pack_line_annotations(self.record.annotations, start_i, end_i, seq_len=n)
            max_lane = max((p[0] for p in placed), default=-1)
        else:
            max_lane = -1
        ann_block_h = (max_lane + 1) * (self.lane_h + self.lane_gap) + (2.0 if max_lane >= 0 else 0.0)
        return ch + ann_block_h + 6.0

    def _sync_scrollbars(self) -> None:
        _f, _cw, ch, _line_h = self._metrics()
        n = len(self._seq_str)
        total_lines = max(1, (n + self.RESIDUES_PER_LINE - 1) // self.RESIDUES_PER_LINE)
        avail_h = max(1.0, float(self.viewport().height()) - 12.0)

        # Walk backward from the last line using exact stacked-annotation heights so
        # scrolling to the bottom always shows the full last row and all its annotation lanes.
        used_h = 0.0
        bottom_vis = 0
        first_bottom_line = total_lines - 1
        for line_idx in range(total_lines - 1, -1, -1):
            lh = self._line_height(line_idx, ch)
            if bottom_vis > 0 and used_h + lh > avail_h:
                break
            used_h += lh
            bottom_vis += 1
            first_bottom_line = line_idx

        vbar = self.verticalScrollBar()
        vbar.setRange(0, max(0, first_bottom_line))
        vbar.setPageStep(max(1, bottom_vis))

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._sync_scrollbars()

    @staticmethod
    def _in_spans_1based(pos_1: int, spans: list[tuple[int, int]]) -> bool:
        for s1, e1 in spans:
            if s1 <= pos_1 <= e1:
                return True
        return False

    def _xy_to_idx(self, x: float, y: float) -> int | None:
        n = len(self._seq_str)
        if n == 0:
            return None
        _f, cw, _ch, line_h = self._metrics()
        left_margin = 56.0
        block_gap = 8.0

        start_i: int | None = None
        end_i: int | None = None
        for y0, y1, s_i, e_i in self._line_rects:
            if y0 <= y <= y1:
                start_i, end_i = s_i, e_i
                break
        if start_i is None:
            if self._line_rects:
                if y < self._line_rects[0][0]:
                    start_i, end_i = self._line_rects[0][2], self._line_rects[0][3]
                else:
                    start_i, end_i = self._line_rects[-1][2], self._line_rects[-1][3]
            else:
                line_idx = self.verticalScrollBar().value() + max(0, int((y - 6.0) // line_h))
                start_i = line_idx * self.RESIDUES_PER_LINE
                end_i = min(n, start_i + self.RESIDUES_PER_LINE)

        rel_x = max(0.0, x - left_margin)
        block_px = self.BLOCK_SIZE * cw + block_gap
        blk = int(rel_x // block_px)
        rem = rel_x - blk * block_px
        off = min(
            max(0, (end_i - start_i) - 1),
            blk * self.BLOCK_SIZE + min(self.BLOCK_SIZE - 1, int(rem // cw)),
        )
        return max(0, min(n - 1, start_i + off))

    def _hit_test_annotation(self, x: float, y: float) -> SequenceAnnotation | None:
        for rect, ann in reversed(self._ann_hit_rects):
            if rect.contains(x, y):
                return ann
        return None

    def paintEvent(self, _event) -> None:
        painter = QPainter(self.viewport())
        try:
            painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)
            vw, vh = self.viewport().width(), self.viewport().height()
            ui_theme = self.preferences.resolved_ui_theme()
            is_dark = is_dark_ui_theme(self.preferences.ui_theme)
            painter.fillRect(0, 0, vw, vh, QColor(ui_theme["canvas_bg"]))

            font, cw, ch, _line_h = self._metrics()
            pos_font = QFont("Courier New", 8)
            feat_font = QFont()
            feat_font.setPointSize(7)
            pos_pen = QPen(QColor(ui_theme["ruler_fg"]))
            text_pen = QPen(QColor(ui_theme["name_fg"]))
            ann_text_pen = QPen(QColor("#ffffff"))
            sel_bg = QColor(ui_theme["block_sel_bg"] if is_dark else "#bbdefb")
            tgt_bg = QColor("#1b3b28" if is_dark else "#c8e6c9")
            exc_bg = QColor("#4a1f24" if is_dark else "#ffcdd2")
            inc_bg = QColor("#453c17" if is_dark else "#fff9c4")
            ann_color_cache: dict[str, QColor] = {}

            left_margin = 56.0
            block_gap = 8.0
            seq = self._seq_str
            n = len(seq)
            rpl = self.RESIDUES_PER_LINE
            scroll_line = self.verticalScrollBar().value()
            total_lines = max(1, (n + rpl - 1) // rpl)
            annotations = self.record.annotations

            def x_for_offset(off: int) -> float:
                return left_margin + off * cw + (off // self.BLOCK_SIZE) * block_gap

            self._line_rects = []
            self._ann_hit_rects = []
            cur_y = 6.0

            for line_idx in range(scroll_line, total_lines):
                if cur_y > vh:
                    break
                start_i = line_idx * rpl
                end_i = min(n, start_i + rpl)
                y_top = cur_y

                painter.setFont(pos_font)
                painter.setPen(pos_pen)
                painter.drawText(
                    QRectF(4.0, y_top, left_margin - 10.0, ch),
                    Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                    str(start_i + 1),
                )

                painter.setFont(font)
                for idx in range(start_i, end_i):
                    off = idx - start_i
                    x0 = x_for_offset(off)
                    rect = QRectF(x0, y_top, cw, ch)
                    pos_1 = idx + 1
                    bg = None
                    if self._sel_range is not None and self._sel_range[0] <= idx <= self._sel_range[1]:
                        bg = sel_bg
                    elif self._in_spans_1based(pos_1, self._excluded):
                        bg = exc_bg
                    elif self._in_spans_1based(pos_1, self._targets):
                        bg = tgt_bg
                    elif self._in_spans_1based(pos_1, self._included):
                        bg = inc_bg
                    if bg is not None:
                        painter.fillRect(rect, bg)
                    painter.setPen(text_pen)
                    painter.drawText(rect, Qt.AlignmentFlag.AlignCenter, seq[idx])

                # Stacked sequence feature tracks below this sequence line
                placed = _pack_line_annotations(annotations, start_i, end_i, seq_len=n) if annotations else []
                max_lane = max((p[0] for p in placed), default=-1)
                ann_y0 = y_top + ch + 2.0
                for lane_idx, a_s, a_e, segs, ann in placed:
                    bar_y = ann_y0 + lane_idx * (self.lane_h + self.lane_gap)
                    col_hex = ann.color or "#1565c0"
                    bar_col = ann_color_cache.get(col_hex)
                    if bar_col is None:
                        bar_col = QColor(col_hex)
                        ann_color_cache[col_hex] = bar_col

                    if len(segs) > 1:
                        lx0 = x_for_offset(a_s - start_i)
                        lx1 = x_for_offset(a_e - start_i) + cw
                        mid_y = bar_y + self.lane_h / 2.0
                        painter.setPen(QPen(bar_col, 1.5))
                        painter.drawLine(int(lx0), int(mid_y), int(lx1), int(mid_y))

                    labeled = False
                    for seg_s1, seg_e1 in segs:
                        s_clip = max(start_i, seg_s1 - 1)
                        e_clip = min(end_i - 1, seg_e1 - 1)
                        if e_clip < s_clip:
                            continue
                        bx0 = x_for_offset(s_clip - start_i)
                        bx1 = x_for_offset(e_clip - start_i) + cw
                        bar_rect = QRectF(bx0, bar_y, max(8.0, bx1 - bx0), self.lane_h)
                        painter.fillRect(bar_rect, bar_col)
                        self._ann_hit_rects.append((bar_rect, ann))
                        if not labeled:
                            painter.setFont(feat_font)
                            painter.setPen(ann_text_pen)
                            arrow = " <" if ann.strand == "-" else (" >" if ann.strand == "+" else "")
                            lbl = f"{ann.label}{arrow}"
                            painter.drawText(
                                bar_rect.adjusted(3, 0, -2, 0),
                                Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                                lbl,
                            )
                            labeled = True

                ann_block_h = (max_lane + 1) * (self.lane_h + self.lane_gap) + (2.0 if max_lane >= 0 else 0.0)
                block_bot = y_top + ch + ann_block_h + 6.0
                self._line_rects.append((y_top, block_bot, start_i, end_i))
                cur_y = block_bot
        finally:
            painter.end()

    def mouseDoubleClickEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            pos = event.position()
            ann = self._hit_test_annotation(pos.x(), pos.y())
            if ann is not None and len(self._seq_str) > 0:
                n = len(self._seq_str)
                segs = ann.resolved_segments(n)
                if segs:
                    s0 = max(0, min(n - 1, segs[0][0] - 1))
                    s1 = max(s0, min(n - 1, segs[-1][1] - 1))
                else:
                    s0 = max(0, min(n - 1, ann.start - 1))
                    s1 = max(s0, min(n - 1, ann.end - 1))
                self._sel_anchor = s0
                self._sel_range = (s0, s1)
                self._dragging = False
                self.viewport().update()
                return
        super().mouseDoubleClickEvent(event)

    def select_to_beginning(self) -> None:
        n = len(self._seq_str)
        if n == 0:
            return
        cur = max(0, min(n, self._cursor_idx))
        if cur > 0:
            self._sel_anchor = cur
            self._sel_range = (0, cur - 1)
            self._cursor_idx = 0
        else:
            self._sel_range = None
        self.viewport().update()

    def select_to_end(self) -> None:
        n = len(self._seq_str)
        if n == 0:
            return
        cur = max(0, min(n - 1, self._cursor_idx))
        self._sel_anchor = cur
        self._sel_range = (cur, n - 1)
        self._cursor_idx = n - 1
        self.viewport().update()

    def keyPressEvent(self, event: QKeyEvent) -> None:
        ctrl = bool(event.modifiers() & Qt.KeyboardModifier.ControlModifier)
        if ctrl and event.key() == Qt.Key.Key_Home:
            self.select_to_beginning()
            return
        if ctrl and event.key() == Qt.Key.Key_End:
            self.select_to_end()
            return
        super().keyPressEvent(event)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        self.setFocus()
        idx = self._xy_to_idx(event.position().x(), event.position().y())
        if event.button() == Qt.MouseButton.RightButton:
            if idx is not None:
                self._cursor_idx = idx
            menu = QMenu(self)
            menu.addAction("Select to Beginning (Ctrl+Home)", self.select_to_beginning)
            menu.addAction("Select to End (Ctrl+End)", self.select_to_end)
            menu.exec(event.globalPosition().toPoint())
            return
        if event.button() != Qt.MouseButton.LeftButton:
            return
        if idx is not None:
            if event.modifiers() & Qt.KeyboardModifier.ShiftModifier:
                anchor = self._sel_anchor if self._sel_anchor is not None else self._cursor_idx
                self._sel_anchor = anchor
                self._cursor_idx = idx
                lo, hi = min(anchor, idx), max(anchor, idx)
                self._sel_range = (lo, hi)
                self._dragging = False
            else:
                self._cursor_idx = idx
                self._sel_anchor = idx
                self._sel_range = (idx, idx)
                self._dragging = True
            self.viewport().update()

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if not self._dragging or self._sel_anchor is None:
            return
        idx = self._xy_to_idx(event.position().x(), event.position().y())
        if idx is not None:
            self._cursor_idx = idx
            if idx < self._sel_anchor:
                self._sel_range = (idx, self._sel_anchor - 1)
            elif idx > self._sel_anchor:
                self._sel_range = (self._sel_anchor, idx)
            else:
                self._sel_range = (idx, idx)
            self.viewport().update()

    def mouseReleaseEvent(self, _event: QMouseEvent) -> None:
        self._dragging = False

class QtPrimer3MainTab(QWidget):
    """Main tab matching Tkinter's Primer3MainTab (sequence selector, 3 region lists, oligo overrides)."""

    def __init__(
        self,
        record: SequenceRecord,
        cfg: Primer3Config,
        preferences: UserPreferences | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.record = record
        self.preferences = preferences or load_preferences()
        self._targets: list[tuple[int, int]] = list(cfg.targets)
        self._excluded: list[tuple[int, int]] = list(cfg.excluded_regions)
        self._included: list[tuple[int, int]] = list(cfg.included_regions)

        root = QVBoxLayout(self)

        # 1. Read-Only Sequence Selector
        self.seq_grp = QGroupBox(self._seq_box_title(record), self)
        seq_lay = QVBoxLayout(self.seq_grp)
        self.selector = _QtReadOnlySequenceSelector(
            record, preferences=self.preferences, parent=self.seq_grp
        )
        self.seq_canvas = self.selector
        seq_lay.addWidget(self.selector)
        root.addWidget(self.seq_grp, stretch=1)

        # 2. Three Region Columns (Targets | Excluded Regions | Included Regions)
        reg_row = QHBoxLayout()
        self.targets_lb = self._build_region_col(
            "Targets", "Add Target", "Delete Target",
            lambda: self._add_span(self._targets, "Target"),
            lambda: self._del_selected(self._targets, self.targets_lb),
        )
        self.excluded_lb = self._build_region_col(
            "Excluded Regions", "Add Excluded", "Delete Excluded",
            lambda: self._add_span(self._excluded, "Excluded Region"),
            lambda: self._del_selected(self._excluded, self.excluded_lb),
        )
        self.included_lb = self._build_region_col(
            "Included Regions", "Add Included", "Delete Included",
            lambda: self._add_span(self._included, "Included Region"),
            lambda: self._del_selected(self._included, self.included_lb),
        )
        reg_row.addWidget(self.targets_lb.parentWidget())
        reg_row.addWidget(self.excluded_lb.parentWidget())
        reg_row.addWidget(self.included_lb.parentWidget())
        root.addLayout(reg_row)

        # 3. Primers & Probe Specification
        oligo_grp = QGroupBox("Primers & Probe Specification", self)
        oligo_lay = QVBoxLayout(oligo_grp)

        r0 = QHBoxLayout()
        self.pick_left_chk = QCheckBox("Pick left primer or use:", oligo_grp)
        self.pick_left_chk.setChecked(cfg.pick_left)
        r0.addWidget(self.pick_left_chk)
        r0.addWidget(QLabel("Left primer", oligo_grp))
        self.left_primer_ed = QLineEdit(cfg.left_primer_seq, oligo_grp)
        r0.addWidget(self.left_primer_ed, stretch=2)
        r0.addWidget(QLabel("5' Overhang", oligo_grp))
        self.left_overhang_ed = QLineEdit(cfg.left_5prime_overhang, oligo_grp)
        r0.addWidget(self.left_overhang_ed, stretch=1)
        oligo_lay.addLayout(r0)

        r1 = QHBoxLayout()
        self.pick_right_chk = QCheckBox("Pick right primer or use:", oligo_grp)
        self.pick_right_chk.setChecked(cfg.pick_right)
        r1.addWidget(self.pick_right_chk)
        r1.addWidget(QLabel("Right primer", oligo_grp))
        self.right_primer_ed = QLineEdit(cfg.right_primer_seq, oligo_grp)
        r1.addWidget(self.right_primer_ed, stretch=2)
        r1.addWidget(QLabel("5' Overhang", oligo_grp))
        self.right_overhang_ed = QLineEdit(cfg.right_5prime_overhang, oligo_grp)
        r1.addWidget(self.right_overhang_ed, stretch=1)
        oligo_lay.addLayout(r1)

        r2 = QHBoxLayout()
        self.pick_probe_chk = QCheckBox("Pick hybridization probe or use:", oligo_grp)
        self.pick_probe_chk.setChecked(cfg.pick_internal_oligo)
        r2.addWidget(self.pick_probe_chk)
        r2.addWidget(QLabel("Hybridization probe", oligo_grp))
        self.probe_seq_ed = QLineEdit(cfg.internal_oligo_seq, oligo_grp)
        r2.addWidget(self.probe_seq_ed, stretch=1)
        oligo_lay.addLayout(r2)

        root.addWidget(oligo_grp)
        self._refresh_all_lists()

    @staticmethod
    def _seq_box_title(record: SequenceRecord) -> str:
        n = len(sanitize_dna_seq(record.ungapped_sequence_str))
        return f"Template Sequence (Read-Only): {record.name} ({n} nt — drag to select)"

    def set_record(self, record: SequenceRecord) -> None:
        self.record = record
        self.seq_grp.setTitle(self._seq_box_title(record))
        self._targets.clear()
        self._excluded.clear()
        self._included.clear()
        self.selector.set_record(record)
        self._refresh_all_lists()

    def _build_region_col(self, title: str, add_lbl: str, del_lbl: str, on_add, on_del) -> QListWidget:
        grp = QGroupBox(title, self)
        lay = QVBoxLayout(grp)
        lb = QListWidget(grp)
        lb.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        lb.setMaximumHeight(82)
        lay.addWidget(lb)
        btns = QHBoxLayout()
        b_add = QPushButton(add_lbl, grp)
        b_add.clicked.connect(on_add)
        b_del = QPushButton(del_lbl, grp)
        b_del.clicked.connect(on_del)
        btns.addWidget(b_add)
        btns.addWidget(b_del)
        lay.addLayout(btns)
        return lb

    def _add_span(self, target_list: list[tuple[int, int]], kind_label: str) -> None:
        sel = self.selector.get_selected_1based_range()
        if sel is None:
            QMessageBox.information(
                self, "No Sequence Selection", f"Drag over the template sequence above to select a {kind_label}."
            )
            return
        s1, e1 = sel
        span = (s1, e1)
        if span not in target_list:
            target_list.append(span)
            self._refresh_all_lists()

    def _del_selected(self, target_list: list[tuple[int, int]], lb: QListWidget) -> None:
        rows = sorted({idx.row() for idx in lb.selectedIndexes()}, reverse=True)
        for r in rows:
            if 0 <= r < len(target_list):
                target_list.pop(r)
        self._refresh_all_lists()

    def _refresh_all_lists(self) -> None:
        for lb, lst in (
            (self.targets_lb, self._targets),
            (self.excluded_lb, self._excluded),
            (self.included_lb, self._included),
        ):
            lb.clear()
            for s1, e1 in lst:
                lb.addItem(f"{s1}..{e1} ({e1 - s1 + 1} bp)")
        self.selector.set_region_overlays(self._targets, self._excluded, self._included)

    def reset_from_config(self, cfg: Primer3Config) -> None:
        self._targets = list(cfg.targets)
        self._excluded = list(cfg.excluded_regions)
        self._included = list(cfg.included_regions)
        self.pick_left_chk.setChecked(cfg.pick_left)
        self.left_primer_ed.setText(cfg.left_primer_seq)
        self.left_overhang_ed.setText(cfg.left_5prime_overhang)
        self.pick_right_chk.setChecked(cfg.pick_right)
        self.right_primer_ed.setText(cfg.right_primer_seq)
        self.right_overhang_ed.setText(cfg.right_5prime_overhang)
        self.pick_probe_chk.setChecked(cfg.pick_internal_oligo)
        self.probe_seq_ed.setText(cfg.internal_oligo_seq)
        self._refresh_all_lists()

    def apply_to_config(self, cfg: Primer3Config) -> None:
        cfg.targets = list(self._targets)
        cfg.excluded_regions = list(self._excluded)
        cfg.included_regions = list(self._included)
        cfg.pick_left = bool(self.pick_left_chk.isChecked())
        cfg.left_primer_seq = sanitize_dna_seq(self.left_primer_ed.text())
        cfg.left_5prime_overhang = sanitize_dna_seq(self.left_overhang_ed.text())
        cfg.pick_right = bool(self.pick_right_chk.isChecked())
        cfg.right_primer_seq = sanitize_dna_seq(self.right_primer_ed.text())
        cfg.right_5prime_overhang = sanitize_dna_seq(self.right_overhang_ed.text())
        cfg.pick_internal_oligo = bool(self.pick_probe_chk.isChecked())
        cfg.internal_oligo_seq = sanitize_dna_seq(self.probe_seq_ed.text())


class QtPrimer3Dialog(QDialog):
    """5-tab PySide6 Primer3 parameter dialog matching Tkinter's Primer3OptionsDialog.

    When `on_design` is provided (non-modal mode), clicking 'Design Primers' launches
    results without closing this parameter window so the user can iteratively refine
    settings if results are unsatisfactory.
    """

    design_requested = Signal(object)

    def __init__(
        self,
        records: list[SequenceRecord],
        default_record_index: int = 0,
        base_config: Primer3Config | None = None,
        preferences: UserPreferences | None = None,
        on_design: Callable[[ToolJobSpec], None] | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.records = records
        self.base_cfg = base_config.clone() if base_config is not None else Primer3Config()
        self.preferences = preferences or load_preferences()
        self._on_design = on_design
        self.result_spec: ToolJobSpec | None = None
        self._field_widgets: dict[str, tuple[QLineEdit, type]] = {}

        self.setWindowTitle("PyBioEdit (Qt) — Design PCR Primers (Primer3)")
        self.resize(860, 660)

        root = QVBoxLayout(self)

        # Top Target Sequence selector
        top_row = QHBoxLayout()
        top_row.addWidget(QLabel("Target Sequence:", self))
        self.target_cb = QComboBox(self)
        for idx, rec in enumerate(records):
            self.target_cb.addItem(f"{idx + 1}: {rec.name} ({len(rec.ungapped_sequence_str)} bp)")
        init_idx = max(0, min(len(records) - 1, default_record_index)) if records else 0
        if records:
            self.target_cb.setCurrentIndex(init_idx)
        self.target_cb.currentIndexChanged.connect(self._on_sequence_changed)
        top_row.addWidget(self.target_cb, stretch=1)
        root.addLayout(top_row)

        # 5-Tab Notebook
        self.tabs = QTabWidget(self)
        root.addWidget(self.tabs, stretch=1)

        init_rec = records[init_idx] if records else SequenceRecord.from_str("Empty", "")
        self.main_tab = QtPrimer3MainTab(
            init_rec, self.base_cfg, preferences=self.preferences, parent=self.tabs
        )
        self.tabs.addTab(self.main_tab, "Main")

        self._build_param_tab("General Settings", self._general_rows(self.base_cfg))
        self._build_param_tab("Advanced Settings", self._advanced_rows(self.base_cfg))
        self._build_param_tab("Internal Oligo", self._internal_rows(self.base_cfg))
        self._build_param_tab("Penalties", self._penalty_rows(self.base_cfg))

        # Footer
        footer = QHBoxLayout()
        reset_btn = QPushButton("Reset Defaults", self)
        reset_btn.clicked.connect(self._reset_defaults)
        footer.addWidget(reset_btn)
        footer.addStretch(1)
        run_btn = QPushButton("Design Primers", self)
        run_btn.setDefault(True)
        run_btn.clicked.connect(self._on_submit)
        footer.addWidget(run_btn)
        cancel_btn = QPushButton("Close" if self._on_design is not None else "Cancel", self)
        cancel_btn.clicked.connect(self.reject)
        footer.addWidget(cancel_btn)
        root.addLayout(footer)

    @staticmethod
    def _general_rows(c: Primer3Config) -> list[tuple[str, str, Any, type]]:
        return [
            ("Product Size Ranges (e.g. 100-300 301-600)", "product_size_ranges", c.product_size_ranges, str),
            ("Primer Size Min (nt)", "primer_min_size", c.primer_min_size, int),
            ("Primer Size Opt (nt)", "primer_opt_size", c.primer_opt_size, int),
            ("Primer Size Max (nt)", "primer_max_size", c.primer_max_size, int),
            ("Primer Tm Min (C)", "primer_min_tm", c.primer_min_tm, float),
            ("Primer Tm Opt (C)", "primer_opt_tm", c.primer_opt_tm, float),
            ("Primer Tm Max (C)", "primer_max_tm", c.primer_max_tm, float),
            ("Max Tm Difference (C)", "primer_max_tm_diff", c.primer_max_tm_diff, float),
            ("Primer GC% Min", "primer_min_gc", c.primer_min_gc, float),
            ("Primer GC% Max", "primer_max_gc", c.primer_max_gc, float),
            ("Max 3' Stability (kcal/mol)", "primer_max_end_stability", c.primer_max_end_stability, float),
            ("Max Poly-X Run", "primer_max_poly_x", c.primer_max_poly_x, int),
            ("GC Clamp", "primer_gc_clamp", c.primer_gc_clamp, int),
            ("Number of Primer Pairs to Return", "primer_num_return", c.primer_num_return, int),
            ("Monovalent Cations (mM)", "primer_salt_monovalent", c.primer_salt_monovalent, float),
            ("Divalent Cations (mM)", "primer_salt_divalent", c.primer_salt_divalent, float),
            ("dNTP Concentration (mM)", "primer_dntp_conc", c.primer_dntp_conc, float),
            ("DNA Concentration (nM)", "primer_dna_conc", c.primer_dna_conc, float),
            ("Tm Formula (0=Breslauer, 1=SantaLucia)", "primer_tm_formula", c.primer_tm_formula, int),
            ("Salt Correction Formula (0..2)", "primer_salt_corrections", c.primer_salt_corrections, int),
            ("Thermodynamic Oligo Alignment", "primer_thermodynamic_oligo_alignment", c.primer_thermodynamic_oligo_alignment, int),
            ("Thermodynamic Template Alignment", "primer_thermodynamic_template_alignment", c.primer_thermodynamic_template_alignment, int),
        ]

    @staticmethod
    def _advanced_rows(c: Primer3Config) -> list[tuple[str, str, Any, type]]:
        return [
            ("Max Ns Accepted in Primer", "primer_max_ns_accepted", c.primer_max_ns_accepted, int),
            ("Liberal Base (1=Yes, 0=No)", "primer_liberal_base", c.primer_liberal_base, int),
            ("First Base Index", "primer_first_base_index", c.primer_first_base_index, int),
            ("Min 3' Distance from Left Target", "primer_min_left_three_prime_distance", c.primer_min_left_three_prime_distance, int),
            ("Min 3' Distance from Right Target", "primer_min_right_three_prime_distance", c.primer_min_right_three_prime_distance, int),
            ("Max Self Complementarity (Any)", "primer_max_self_any", c.primer_max_self_any, float),
            ("Max Self Complementarity (3' End)", "primer_max_self_end", c.primer_max_self_end, float),
            ("Max Pair Complementarity (Any)", "primer_pair_max_compl_any", c.primer_pair_max_compl_any, float),
            ("Max Pair Complementarity (3' End)", "primer_pair_max_compl_end", c.primer_pair_max_compl_end, float),
            ("Max Hairpin (kcal/mol or score)", "primer_max_hairpin", c.primer_max_hairpin, float),
            ("Max Template Mispriming", "primer_max_template_mispriming", c.primer_max_template_mispriming, float),
            ("Max Pair Template Mispriming", "primer_pair_max_template_mispriming", c.primer_pair_max_template_mispriming, float),
            ("Library Ambiguity Codes Consensus", "primer_lib_ambiguity_codes_consensus", c.primer_lib_ambiguity_codes_consensus, int),
            ("Lowercase Masking", "primer_lowercase_masking", c.primer_lowercase_masking, int),
            ("Pick Anyway (Ignore Constraints)", "primer_pick_anyway", c.primer_pick_anyway, int),
            ("Explain Flag", "primer_explain_flag", c.primer_explain_flag, int),
        ]

    @staticmethod
    def _internal_rows(c: Primer3Config) -> list[tuple[str, str, Any, type]]:
        return [
            ("Internal Oligo Min Size (nt)", "primer_internal_min_size", c.primer_internal_min_size, int),
            ("Internal Oligo Opt Size (nt)", "primer_internal_opt_size", c.primer_internal_opt_size, int),
            ("Internal Oligo Max Size (nt)", "primer_internal_max_size", c.primer_internal_max_size, int),
            ("Internal Oligo Min Tm (C)", "primer_internal_min_tm", c.primer_internal_min_tm, float),
            ("Internal Oligo Opt Tm (C)", "primer_internal_opt_tm", c.primer_internal_opt_tm, float),
            ("Internal Oligo Max Tm (C)", "primer_internal_max_tm", c.primer_internal_max_tm, float),
            ("Internal Oligo Min GC%", "primer_internal_min_gc", c.primer_internal_min_gc, float),
            ("Internal Oligo Max GC%", "primer_internal_max_gc", c.primer_internal_max_gc, float),
            ("Internal Oligo Max Poly-X", "primer_internal_max_poly_x", c.primer_internal_max_poly_x, int),
            ("Internal Oligo Max Ns", "primer_internal_max_ns_accepted", c.primer_internal_max_ns_accepted, int),
            ("Internal Oligo Max Self Any", "primer_internal_max_self_any", c.primer_internal_max_self_any, float),
            ("Internal Oligo Max Self End", "primer_internal_max_self_end", c.primer_internal_max_self_end, float),
            ("Internal Oligo Max Hairpin", "primer_internal_max_hairpin", c.primer_internal_max_hairpin, float),
            ("Internal Oligo Monovalent Salt (mM)", "primer_internal_salt_monovalent", c.primer_internal_salt_monovalent, float),
            ("Internal Oligo DNA Conc (nM)", "primer_internal_dna_conc", c.primer_internal_dna_conc, float),
        ]

    @staticmethod
    def _penalty_rows(c: Primer3Config) -> list[tuple[str, str, Any, type]]:
        return [
            ("Weight Tm < Opt", "primer_wt_tm_lt", c.primer_wt_tm_lt, float),
            ("Weight Tm > Opt", "primer_wt_tm_gt", c.primer_wt_tm_gt, float),
            ("Weight Size < Opt", "primer_wt_size_lt", c.primer_wt_size_lt, float),
            ("Weight Size > Opt", "primer_wt_size_gt", c.primer_wt_size_gt, float),
            ("Weight GC% < Min", "primer_wt_gc_percent_lt", c.primer_wt_gc_percent_lt, float),
            ("Weight GC% > Max", "primer_wt_gc_percent_gt", c.primer_wt_gc_percent_gt, float),
            ("Weight Self Any", "primer_wt_self_any", c.primer_wt_self_any, float),
            ("Weight Self End", "primer_wt_self_end", c.primer_wt_self_end, float),
            ("Weight Hairpin", "primer_wt_hairpin", c.primer_wt_hairpin, float),
            ("Weight Num Ns", "primer_wt_num_ns", c.primer_wt_num_ns, float),
            ("Weight 3' End Stability", "primer_wt_end_stability", c.primer_wt_end_stability, float),
            ("Pair Weight Product Size < Opt", "primer_pair_wt_product_size_lt", c.primer_pair_wt_product_size_lt, float),
            ("Pair Weight Product Size > Opt", "primer_pair_wt_product_size_gt", c.primer_pair_wt_product_size_gt, float),
            ("Pair Weight Compl Any", "primer_pair_wt_compl_any", c.primer_pair_wt_compl_any, float),
            ("Pair Weight Compl End", "primer_pair_wt_compl_end", c.primer_pair_wt_compl_end, float),
            ("Pair Weight Template Mispriming", "primer_pair_wt_template_mispriming", c.primer_pair_wt_template_mispriming, float),
            ("Internal Weight Tm < Opt", "primer_internal_wt_tm_lt", c.primer_internal_wt_tm_lt, float),
            ("Internal Weight Tm > Opt", "primer_internal_wt_tm_gt", c.primer_internal_wt_tm_gt, float),
            ("Internal Weight Size < Opt", "primer_internal_wt_size_lt", c.primer_internal_wt_size_lt, float),
            ("Internal Weight Size > Opt", "primer_internal_wt_size_gt", c.primer_internal_wt_size_gt, float),
            ("Internal Weight GC% < Min", "primer_internal_wt_gc_percent_lt", c.primer_internal_wt_gc_percent_lt, float),
            ("Internal Weight GC% > Max", "primer_internal_wt_gc_percent_gt", c.primer_internal_wt_gc_percent_gt, float),
            ("Internal Weight Self Any", "primer_internal_wt_self_any", c.primer_internal_wt_self_any, float),
            ("Internal Weight Self End", "primer_internal_wt_self_end", c.primer_internal_wt_self_end, float),
            ("Internal Weight Hairpin", "primer_internal_wt_hairpin", c.primer_internal_wt_hairpin, float),
        ]

    def _build_param_tab(self, title: str, rows: list[tuple[str, str, Any, type]]) -> None:
        scroll = QScrollArea(self.tabs)
        scroll.setWidgetResizable(True)
        inner = QWidget(scroll)
        form = QFormLayout(inner)
        for label, attr, val, cast_type in rows:
            ed = QLineEdit(str(val), inner)
            if cast_type is not str:
                ed.setMaximumWidth(140)
            form.addRow(label + ":", ed)
            self._field_widgets[attr] = (ed, cast_type)
        scroll.setWidget(inner)
        self.tabs.addTab(scroll, title)

    def _on_sequence_changed(self, idx: int) -> None:
        if 0 <= idx < len(self.records):
            self.main_tab.set_record(self.records[idx])

    def _reset_defaults(self) -> None:
        defaults = Primer3Config()
        self.main_tab.reset_from_config(defaults)
        for attr, (ed, _tp) in self._field_widgets.items():
            ed.setText(str(getattr(defaults, attr)))

    def _collect_config(self) -> Primer3Config:
        cfg = self.base_cfg.clone()
        self.main_tab.apply_to_config(cfg)
        for attr, (ed, cast_type) in self._field_widgets.items():
            raw = ed.text().strip()
            try:
                setattr(cfg, attr, cast_type(raw) if raw != "" else getattr(cfg, attr))
            except ValueError as exc:
                raise ValueError(f"Invalid value for '{attr}': {raw!r}") from exc
        return cfg

    def _on_submit(self) -> None:
        try:
            cfg = self._collect_config()
        except ValueError as exc:
            QMessageBox.warning(self, "Invalid Primer3 Parameter", str(exc))
            return
        self.result_spec = ToolJobSpec(
            tool_id="primer3_core",
            records=[r.clone() for r in self.records],
            params={"primer3_config": cfg},
            target_record_index=max(0, self.target_cb.currentIndex()),
        )
        self.design_requested.emit(self.result_spec)
        if self._on_design is not None:
            self._on_design(self.result_spec)
        else:
            self.accept()
