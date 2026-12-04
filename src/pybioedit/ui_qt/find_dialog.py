"""Reusable non-modal PySide6 Find dialog for Alignment and Sequence Editor windows."""

from __future__ import annotations

from typing import Callable

from PySide6.QtCore import Qt
from PySide6.QtGui import QKeySequence, QShortcut
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
)

from ..models.search import (
    SEARCH_MODE_LABELS,
    SearchMatch,
    SearchMode,
    reverse_complement_iupac,
    search_records,
)
from ..models.sequence import SequenceRecord


class QtFindDialog(QDialog):
    """Non-modal Find dialog with Exact/IUPAC/Regex modes, RevComp, scope, and Previous/Next navigation."""

    def __init__(
        self,
        get_records: Callable[[], list[SequenceRecord]],
        get_selected_indices: Callable[[], list[int]],
        get_seq_type: Callable[[], str],
        on_navigate: Callable[[SearchMatch, int, int], None],
        allow_scope_toggle: bool = True,
        title: str = "Find in Sequence",
        parent=None,
    ):
        super().__init__(parent)
        self._get_records = get_records
        self._get_selected_indices = get_selected_indices
        self._get_seq_type = get_seq_type
        self._on_navigate = on_navigate
        self._allow_scope_toggle = allow_scope_toggle

        self.matches: list[SearchMatch] = []
        self.current_index: int = -1
        self._last_key: tuple | None = None

        self.setWindowTitle(title)
        self.setModal(False)
        self.resize(540, 185)

        root = QVBoxLayout(self)
        root.setContentsMargins(10, 10, 10, 10)
        root.setSpacing(8)

        # Row 1: Query input + RevComp Query button
        q_row = QHBoxLayout()
        q_row.addWidget(QLabel("Find:", self))
        self.query_ed = QLineEdit(self)
        self.query_ed.setPlaceholderText("Enter sequence motif or pattern...")
        self.query_ed.textChanged.connect(self._on_query_or_option_changed)
        self.query_ed.returnPressed.connect(self.find_next)
        q_row.addWidget(self.query_ed, stretch=1)

        self.revcomp_query_btn = QPushButton("RevComp Query", self)
        self.revcomp_query_btn.setToolTip("Replace query text with its DNA/IUPAC reverse complement")
        self.revcomp_query_btn.clicked.connect(self._revcomp_query_text)
        q_row.addWidget(self.revcomp_query_btn)
        root.addLayout(q_row)

        # Row 2: Match mode + Strand checkboxes
        opt_row = QHBoxLayout()
        opt_row.addWidget(QLabel("Mode:", self))
        self.mode_cb = QComboBox(self)
        for key in ("exact", "iupac", "regex"):
            self.mode_cb.addItem(SEARCH_MODE_LABELS[key], key)
        self.mode_cb.setCurrentIndex(0)  # Default: Exact
        self.mode_cb.currentIndexChanged.connect(self._on_query_or_option_changed)
        opt_row.addWidget(self.mode_cb)

        self.fwd_chk = QCheckBox("Forward (+)", self)
        self.fwd_chk.setChecked(True)
        self.fwd_chk.toggled.connect(self._on_query_or_option_changed)
        opt_row.addWidget(self.fwd_chk)

        self.rev_chk = QCheckBox("Reverse Complement (-)", self)
        self.rev_chk.setChecked(False)
        self.rev_chk.toggled.connect(self._on_query_or_option_changed)
        opt_row.addWidget(self.rev_chk)
        opt_row.addStretch(1)
        root.addLayout(opt_row)

        # Row 3: Scope toggle (Alignment window only) — defaults to Selected sequences only
        self.selected_only_chk = QCheckBox("Search selected sequence(s) only", self)
        self.selected_only_chk.setChecked(True)
        self.selected_only_chk.toggled.connect(self._on_query_or_option_changed)
        if self._allow_scope_toggle:
            root.addWidget(self.selected_only_chk)
        else:
            self.selected_only_chk.setVisible(False)

        # Row 4: Status label + Previous / Next / Close
        nav_row = QHBoxLayout()
        self.status_lbl = QLabel("Enter a query and press Enter or Next.", self)
        self.status_lbl.setWordWrap(True)
        nav_row.addWidget(self.status_lbl, stretch=1)

        self.prev_btn = QPushButton("Previous", self)
        self.prev_btn.clicked.connect(self.find_previous)
        nav_row.addWidget(self.prev_btn)

        self.next_btn = QPushButton("Next", self)
        self.next_btn.setDefault(True)
        self.next_btn.clicked.connect(self.find_next)
        nav_row.addWidget(self.next_btn)

        close_btn = QPushButton("Close", self)
        close_btn.clicked.connect(self.close)
        nav_row.addWidget(close_btn)
        root.addLayout(nav_row)

        # Shortcuts for Shift+Enter / F3 / Shift+F3
        QShortcut(QKeySequence("Shift+Return"), self, activated=self.find_previous)
        QShortcut(QKeySequence("Shift+Enter"), self, activated=self.find_previous)
        QShortcut(QKeySequence("F3"), self, activated=self.find_next)
        QShortcut(QKeySequence("Shift+F3"), self, activated=self.find_previous)

        self._sync_dna_controls()

    def _sync_dna_controls(self) -> None:
        is_aa = (self._get_seq_type() or "DNA").strip().upper() == "AA"
        self.rev_chk.setEnabled(not is_aa)
        self.revcomp_query_btn.setEnabled(not is_aa)
        if is_aa:
            self.rev_chk.setChecked(False)

    def open_with_query(self, initial_query: str = "") -> None:
        """Show and focus the Find dialog, optionally pre-filling `initial_query`."""
        self._sync_dna_controls()
        if initial_query:
            self.query_ed.setText(initial_query)
        self.show()
        self.raise_()
        self.activateWindow()
        self.query_ed.setFocus()
        self.query_ed.selectAll()

    def _revcomp_query_text(self) -> None:
        txt = self.query_ed.text().strip()
        if not txt:
            return
        self.query_ed.setText(reverse_complement_iupac(txt))

    def _current_mode(self) -> SearchMode:
        return (self.mode_cb.currentData() or "exact")  # type: ignore[return-value]

    def _on_query_or_option_changed(self) -> None:
        self._last_key = None
        self.current_index = -1
        q = self.query_ed.text().strip()
        if not q:
            self.matches = []
            self.status_lbl.setStyleSheet("")
            self.status_lbl.setText("Enter a query and press Enter or Next.")
            return
        self._recompute_matches(silent_empty=False)

    def _compute_search_key(self) -> tuple:
        recs = self._get_records()
        sel_only = bool(self.selected_only_chk.isChecked()) if self._allow_scope_toggle else False
        sel_idx = tuple(self._get_selected_indices()) if sel_only else tuple(range(len(recs)))
        seq_sig = tuple((r.name, len(r.seq), r.topology) for r in recs)
        return (
            self.query_ed.text().strip(),
            self._current_mode(),
            bool(self.fwd_chk.isChecked()),
            bool(self.rev_chk.isChecked()),
            sel_only,
            sel_idx,
            self._get_seq_type(),
            seq_sig,
        )

    def _recompute_matches(self, silent_empty: bool = False) -> bool:
        self._sync_dna_controls()
        recs = self._get_records()
        q = self.query_ed.text().strip()
        if not q or not recs:
            self.matches = []
            self.current_index = -1
            self.status_lbl.setStyleSheet("")
            self.status_lbl.setText("No sequences to search." if not recs else "Enter a query.")
            return False

        if not self.fwd_chk.isChecked() and not self.rev_chk.isChecked():
            self.matches = []
            self.current_index = -1
            self.status_lbl.setStyleSheet("color: #c62828;")
            self.status_lbl.setText("Select at least one strand (Forward or Reverse Complement).")
            return False

        target_indices: list[int] | None = None
        if self._allow_scope_toggle and self.selected_only_chk.isChecked():
            sel = self._get_selected_indices()
            target_indices = sel if sel else [0]

        try:
            self.matches = search_records(
                records=recs,
                query=q,
                mode=self._current_mode(),
                search_forward=bool(self.fwd_chk.isChecked()),
                search_revcomp=bool(self.rev_chk.isChecked()),
                target_indices=target_indices,
                seq_type=self._get_seq_type(),
                ignore_gaps=True,
                overlapping=True,
            )
        except ValueError as exc:
            self.matches = []
            self.current_index = -1
            self.status_lbl.setStyleSheet("color: #c62828;")
            self.status_lbl.setText(str(exc))
            return False

        self._last_key = self._compute_search_key()
        self.status_lbl.setStyleSheet("")
        if not self.matches:
            self.current_index = -1
            if not silent_empty:
                self.status_lbl.setText("No matches found.")
            return False
        self.status_lbl.setText(f"{len(self.matches)} match(es) found — click Next or Previous.")
        return True

    def _ensure_fresh_matches(self) -> bool:
        key = self._compute_search_key()
        if key != self._last_key:
            self.current_index = -1
            return self._recompute_matches()
        return bool(self.matches)

    def _navigate_to(self, idx: int) -> SearchMatch | None:
        if not self.matches:
            return None
        idx = idx % len(self.matches)
        self.current_index = idx
        m = self.matches[idx]
        wrap_tag = " [wraps origin]" if m.wraps_origin else ""
        self.status_lbl.setStyleSheet("")
        self.status_lbl.setText(
            f"Match {idx + 1} of {len(self.matches)} ({m.strand} strand) — "
            f"{m.record_name}: {m.ungapped_start}..{m.ungapped_end}{wrap_tag}"
        )
        self._on_navigate(m, idx, len(self.matches))
        return m

    def find_next(self) -> SearchMatch | None:
        if not self._ensure_fresh_matches():
            return None
        next_idx = 0 if self.current_index < 0 else (self.current_index + 1) % len(self.matches)
        return self._navigate_to(next_idx)

    def find_previous(self) -> SearchMatch | None:
        if not self._ensure_fresh_matches():
            return None
        prev_idx = (len(self.matches) - 1) if self.current_index < 0 else (self.current_index - 1) % len(self.matches)
        return self._navigate_to(prev_idx)
