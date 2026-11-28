"""Reusable PySide6 Restriction Enzyme Selector widget and dialog.

Supports live search by enzyme name, isoschizomer name, or recognition sequence,
bulk category include/exclude, isoschizomer deduplication (on by default with
commercial priority), and separation of cutting vs. non-cutting enzymes.
"""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..models.restriction import (
    ENZYME_CATEGORY_LABELS,
    EnzymeCategory,
    EnzymeScanResult,
    RestrictionEnzyme,
    filter_enzymes_by_category,
    scan_restriction_enzymes,
    search_enzymes,
)
from ..models.sequence import SequenceRecord

_ORDERED_CATEGORIES: tuple[EnzymeCategory, ...] = (
    "all",
    "unique",
    "less_than_n",
    "large",
    "6_base",
    "5_base",
    "4_base",
    "type_iis",
    "degenerate",
    "non_cutters",
)


class QtEnzymeSelectorWidget(QWidget):
    """Embeddable restriction enzyme selector reusable across Map, Editor, and Digest windows."""

    # Emits (selected_cutting_names, selected_non_cutting_names)
    selection_changed = Signal(object, object)

    def __init__(
        self,
        record: SequenceRecord,
        initial_selected: set[str] | None = None,
        deduplicate_isoschizomers: bool = True,
        parent=None,
    ):
        super().__init__(parent)
        self.record = record
        self._deduplicate: bool = bool(deduplicate_isoschizomers)
        self._selected: set[str] = set()
        self._scan: EnzymeScanResult = scan_restriction_enzymes(
            record, deduplicate_isoschizomers=self._deduplicate
        )

        if initial_selected is not None:
            self._selected = {n for n in initial_selected if n in self._scan.enzymes}
        else:
            self._selected = set(filter_enzymes_by_category(self._scan, "unique"))

        self._build_ui()
        self._refresh_tables()

    def _build_ui(self) -> None:
        root = QVBoxLayout(self)
        root.setContentsMargins(6, 6, 6, 6)

        # Top search & deduplication bar
        top_row = QHBoxLayout()
        top_row.addWidget(QLabel("Search (Name / Site):", self))
        self.search_ed = QLineEdit(self)
        self.search_ed.setPlaceholderText("e.g. EcoRI, BsaI, GAATTC, GGTCTC...")
        self.search_ed.textChanged.connect(self._refresh_available_table)
        top_row.addWidget(self.search_ed, stretch=1)

        self.dedup_chk = QCheckBox("Deduplicate isoschizomers (prefer commercial)", self)
        self.dedup_chk.setChecked(self._deduplicate)
        self.dedup_chk.toggled.connect(self._on_dedup_toggled)
        top_row.addWidget(self.dedup_chk)
        root.addLayout(top_row)

        # Bulk category controls
        cat_box = QGroupBox("Bulk Category Selection", self)
        cat_lay = QHBoxLayout(cat_box)
        cat_lay.addWidget(QLabel("Category:", cat_box))

        self.cat_cb = QComboBox(cat_box)
        for cat_key in _ORDERED_CATEGORIES:
            self.cat_cb.addItem(ENZYME_CATEGORY_LABELS[cat_key], cat_key)
        self.cat_cb.currentIndexChanged.connect(self._on_category_combo_changed)
        cat_lay.addWidget(self.cat_cb, stretch=1)

        self.max_cuts_lbl = QLabel("N <", cat_box)
        self.max_cuts_sb = QSpinBox(cat_box)
        self.max_cuts_sb.setRange(2, 50)
        self.max_cuts_sb.setValue(3)
        self.max_cuts_sb.valueChanged.connect(self._refresh_available_table)
        cat_lay.addWidget(self.max_cuts_lbl)
        cat_lay.addWidget(self.max_cuts_sb)

        self.cutting_only_chk = QCheckBox("Cutting only", cat_box)
        self.cutting_only_chk.setChecked(True)
        self.cutting_only_chk.toggled.connect(self._refresh_available_table)
        self.cutting_only_chk.setToolTip(
            "When adding size/Type IIS/degenerate categories, include only enzymes that cut this sequence."
        )
        cat_lay.addWidget(self.cutting_only_chk)

        add_cat_btn = QPushButton("+ Add Category", cat_box)
        add_cat_btn.clicked.connect(self._on_add_category_clicked)
        cat_lay.addWidget(add_cat_btn)

        rem_cat_btn = QPushButton("- Remove Category", cat_box)
        rem_cat_btn.clicked.connect(self._on_remove_category_clicked)
        cat_lay.addWidget(rem_cat_btn)
        root.addWidget(cat_box)
        self._on_category_combo_changed()

        # Dual-pane splitter: Available vs Included
        splitter = QSplitter(Qt.Orientation.Horizontal, self)
        root.addWidget(splitter, stretch=1)

        # Left pane: Available enzymes
        left_w = QWidget(splitter)
        left_lay = QVBoxLayout(left_w)
        left_lay.setContentsMargins(0, 0, 0, 0)
        self.avail_lbl = QLabel("Available Enzymes", left_w)
        left_lay.addWidget(self.avail_lbl)

        self.avail_table = QTableWidget(0, 6, left_w)
        self.avail_table.setHorizontalHeaderLabels(
            ["Enzyme", "Site", "Non-N", "Cuts", "Overhang", "Flags"]
        )
        self.avail_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.avail_table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.avail_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.avail_table.setSortingEnabled(True)
        self.avail_table.itemDoubleClicked.connect(self._add_selected_available)
        left_lay.addWidget(self.avail_table, stretch=1)

        left_btns = QHBoxLayout()
        add_sel_btn = QPushButton("Add Selected ->", left_w)
        add_sel_btn.clicked.connect(self._add_selected_available)
        left_btns.addWidget(add_sel_btn)

        add_all_btn = QPushButton("Add All Filtered ->", left_w)
        add_all_btn.clicked.connect(self._add_all_filtered)
        left_btns.addWidget(add_all_btn)
        left_lay.addLayout(left_btns)

        # Right pane: Selected enzymes
        right_w = QWidget(splitter)
        right_lay = QVBoxLayout(right_w)
        right_lay.setContentsMargins(0, 0, 0, 0)
        self.sel_lbl = QLabel("Selected Enzymes", right_w)
        right_lay.addWidget(self.sel_lbl)

        self.sel_table = QTableWidget(0, 3, right_w)
        self.sel_table.setHorizontalHeaderLabels(["Enzyme", "Site", "Cuts"])
        self.sel_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.sel_table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.sel_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.sel_table.setSortingEnabled(True)
        self.sel_table.itemDoubleClicked.connect(self._remove_selected_included)
        right_lay.addWidget(self.sel_table, stretch=1)

        right_btns = QHBoxLayout()
        rem_sel_btn = QPushButton("<- Remove Selected", right_w)
        rem_sel_btn.clicked.connect(self._remove_selected_included)
        right_btns.addWidget(rem_sel_btn)

        clr_btn = QPushButton("Clear All", right_w)
        clr_btn.clicked.connect(self.clear_selection)
        right_btns.addWidget(clr_btn)
        right_lay.addLayout(right_btns)

        splitter.setSizes([520, 360])

    # --- Public API ---

    @property
    def scan_result(self) -> EnzymeScanResult:
        return self._scan

    @property
    def deduplicate_isoschizomers(self) -> bool:
        return self._deduplicate

    def selected_enzymes(self) -> set[str]:
        return set(self._selected)

    def selected_cutting_enzymes(self) -> set[str]:
        return {n for n in self._selected if self._scan.cut_counts.get(n, 0) > 0}

    def selected_non_cutting_enzymes(self) -> set[str]:
        return {n for n in self._selected if self._scan.cut_counts.get(n, 0) == 0}

    def set_record(self, record: SequenceRecord) -> None:
        self.record = record
        self._rescan()

    def add_category(
        self,
        category: EnzymeCategory,
        max_cuts: int | None = None,
        cutting_only: bool | None = None,
    ) -> int:
        mc = int(self.max_cuts_sb.value()) if max_cuts is None else int(max_cuts)
        co = bool(self.cutting_only_chk.isChecked()) if cutting_only is None else bool(cutting_only)
        names = filter_enzymes_by_category(
            self._scan,
            category,
            max_cuts=mc,
            cutting_only_for_site_categories=co,
        )
        before = len(self._selected)
        self._selected.update(names)
        self._refresh_selected_table()
        self._emit_change()
        return len(self._selected) - before

    def remove_category(
        self,
        category: EnzymeCategory,
        max_cuts: int | None = None,
    ) -> int:
        mc = int(self.max_cuts_sb.value()) if max_cuts is None else int(max_cuts)
        names = filter_enzymes_by_category(
            self._scan,
            category,
            max_cuts=mc,
            cutting_only_for_site_categories=False,
        )
        before = len(self._selected)
        self._selected.difference_update(names)
        self._refresh_selected_table()
        self._emit_change()
        return before - len(self._selected)

    def clear_selection(self) -> None:
        self._selected.clear()
        self._refresh_selected_table()
        self._emit_change()

    # --- Internal slots ---

    def _emit_change(self) -> None:
        self.selection_changed.emit(
            self.selected_cutting_enzymes(),
            self.selected_non_cutting_enzymes(),
        )

    def _rescan(self) -> None:
        old_selected = set(self._selected)
        self._scan = scan_restriction_enzymes(
            self.record, deduplicate_isoschizomers=self._deduplicate
        )
        # Preserve any selected enzymes still present (or map isoschizomers to their rep)
        new_sel: set[str] = set()
        for name, enz in self._scan.enzymes.items():
            if name in old_selected or any(iso in old_selected for iso in enz.isoschizomers):
                new_sel.add(name)
        self._selected = new_sel
        self._refresh_tables()
        self._emit_change()

    def _on_dedup_toggled(self, checked: bool) -> None:
        self._deduplicate = bool(checked)
        self._rescan()

    def _on_category_combo_changed(self) -> None:
        cat = self.cat_cb.currentData()
        is_lt = cat == "less_than_n"
        self.max_cuts_lbl.setVisible(is_lt)
        self.max_cuts_sb.setVisible(is_lt)
        self.cutting_only_chk.setVisible(cat not in ("all", "unique", "less_than_n", "non_cutters"))
        if hasattr(self, "avail_table"):
            self._refresh_available_table()

    def _on_add_category_clicked(self) -> None:
        cat = self.cat_cb.currentData()
        if cat:
            self.add_category(cat)

    def _on_remove_category_clicked(self) -> None:
        cat = self.cat_cb.currentData()
        if cat:
            self.remove_category(cat)

    @staticmethod
    def _enzyme_flags(enz: RestrictionEnzyme) -> str:
        flags: list[str] = []
        if enz.is_type_iis:
            flags.append("Type IIS")
        if enz.is_degenerate:
            flags.append("Degenerate")
        if enz.isoschizomers:
            flags.append(f"+{len(enz.isoschizomers)} iso")
        return ", ".join(flags)

    def _refresh_tables(self) -> None:
        self._refresh_available_table()
        self._refresh_selected_table()

    def _refresh_available_table(self) -> None:
        cat = self.cat_cb.currentData() or "all"
        cat_names = set(
            filter_enzymes_by_category(
                self._scan,
                cat,
                max_cuts=int(self.max_cuts_sb.value()),
                cutting_only_for_site_categories=(
                    False if cat == "all" else bool(self.cutting_only_chk.isChecked())
                ),
            )
        )
        names = [
            n for n in search_enzymes(self.search_ed.text(), self._scan.enzymes)
            if n in cat_names
        ]
        was_sorting = self.avail_table.isSortingEnabled()
        self.avail_table.setSortingEnabled(False)
        self.avail_table.setRowCount(len(names))
        for r, name in enumerate(names):
            enz = self._scan.enzymes[name]
            cnt = self._scan.cut_counts.get(name, 0)
            vals: list[object] = [
                name,
                enz.formatted_site,
                int(enz.effective_site_len),
                int(cnt),
                enz.overhang,
                self._enzyme_flags(enz),
            ]
            for c, val in enumerate(vals):
                item = QTableWidgetItem()
                if isinstance(val, int):
                    item.setData(Qt.ItemDataRole.EditRole, val)
                else:
                    item.setText(str(val))
                if c == 0 and enz.isoschizomers:
                    item.setToolTip("Isoschizomers: " + ", ".join(enz.isoschizomers))
                self.avail_table.setItem(r, c, item)
        self.avail_table.setSortingEnabled(was_sorting)
        self.avail_table.resizeColumnsToContents()
        self.avail_lbl.setText(f"Available Enzymes ({len(names)})")

    def _refresh_selected_table(self) -> None:
        names = sorted(self._selected, key=lambda s: s.lower())
        was_sorting = self.sel_table.isSortingEnabled()
        self.sel_table.setSortingEnabled(False)
        self.sel_table.setRowCount(len(names))
        n_cut = 0
        n_non = 0
        for r, name in enumerate(names):
            enz = self._scan.enzymes[name]
            cnt = self._scan.cut_counts.get(name, 0)
            if cnt > 0:
                n_cut += 1
            else:
                n_non += 1
            vals: list[object] = [name, enz.formatted_site, int(cnt)]
            for c, val in enumerate(vals):
                item = QTableWidgetItem()
                if isinstance(val, int):
                    item.setData(Qt.ItemDataRole.EditRole, val)
                else:
                    item.setText(str(val))
                self.sel_table.setItem(r, c, item)
        self.sel_table.setSortingEnabled(was_sorting)
        self.sel_table.resizeColumnsToContents()
        self.sel_lbl.setText(f"Selected ({n_cut} cutting, {n_non} non-cutting)")

    def _add_selected_available(self) -> None:
        rows = sorted({idx.row() for idx in self.avail_table.selectedIndexes()})
        changed = False
        for r in rows:
            item = self.avail_table.item(r, 0)
            if item is not None and item.text() in self._scan.enzymes:
                self._selected.add(item.text())
                changed = True
        if changed:
            self._refresh_selected_table()
            self._emit_change()

    def _add_all_filtered(self) -> None:
        changed = False
        for r in range(self.avail_table.rowCount()):
            item = self.avail_table.item(r, 0)
            if item is not None and item.text() in self._scan.enzymes:
                self._selected.add(item.text())
                changed = True
        if changed:
            self._refresh_selected_table()
            self._emit_change()

    def _remove_selected_included(self) -> None:
        rows = sorted({idx.row() for idx in self.sel_table.selectedIndexes()})
        changed = False
        for r in rows:
            item = self.sel_table.item(r, 0)
            if item is not None:
                self._selected.discard(item.text())
                changed = True
        if changed:
            self._refresh_selected_table()
            self._emit_change()


class QtEnzymeSelectorDialog(QDialog):
    """Modal dialog wrapper around QtEnzymeSelectorWidget."""

    def __init__(
        self,
        record: SequenceRecord,
        initial_selected: set[str] | None = None,
        deduplicate_isoschizomers: bool = True,
        parent=None,
    ):
        super().__init__(parent)
        self.setWindowTitle(f"Select Restriction Enzymes — {record.name}")
        self.resize(920, 560)

        lay = QVBoxLayout(self)
        self.selector = QtEnzymeSelectorWidget(
            record,
            initial_selected=initial_selected,
            deduplicate_isoschizomers=deduplicate_isoschizomers,
            parent=self,
        )
        lay.addWidget(self.selector, stretch=1)

        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
            self,
        )
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    @property
    def selected_enzymes(self) -> set[str]:
        return self.selector.selected_enzymes()

    @property
    def selected_cutting(self) -> set[str]:
        return self.selector.selected_cutting_enzymes()

    @property
    def selected_non_cutting(self) -> set[str]:
        return self.selector.selected_non_cutting_enzymes()

    @property
    def deduplicate_isoschizomers(self) -> bool:
        return self.selector.deduplicate_isoschizomers
