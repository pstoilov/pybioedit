"""PySide6 tabbed Preferences dialog for Appearance, Color Schemes, External Tools, and Shortcuts."""

from __future__ import annotations

from typing import Callable

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QTabWidget,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..config.keybindings import (
    ACTION_GROUPS,
    ACTION_LABELS,
    DEFAULT_KEYBINDINGS,
    detect_shortcut_conflicts,
    portable_to_tk_shortcut,
    tk_shortcut_to_portable,
)
from ..config.preferences import (
    EXTERNAL_TOOL_KEYS,
    UserPreferences,
    get_preferences_path,
    save_preferences,
)
from ..config.themes import AA_COLOR_SCHEMES, NUC_COLOR_SCHEMES, UI_THEMES


class QtPreferencesDialog(QDialog):
    """Modal PySide6 preferences dialog saving UserPreferences and notifying open windows."""

    def __init__(
        self,
        preferences: UserPreferences,
        on_apply: Callable[[UserPreferences], None] | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self._working = preferences.clone()
        self._on_apply = on_apply

        self.setWindowTitle("PyBioEdit (Qt) — Preferences")
        self.resize(780, 560)

        root_layout = QVBoxLayout(self)
        self.tabs = QTabWidget(self)
        root_layout.addWidget(self.tabs, stretch=1)

        self._build_appearance_tab()
        self._build_colors_tab()
        self._build_tools_tab()
        self._build_shortcuts_tab()

        footer = QHBoxLayout()
        footer.addWidget(QLabel(f"Config: {get_preferences_path()}", self))
        footer.addStretch(1)

        reset_btn = QPushButton("Reset All Defaults", self)
        reset_btn.clicked.connect(self._on_reset_all)
        footer.addWidget(reset_btn)

        save_btn = QPushButton("Save & Apply", self)
        save_btn.setDefault(True)
        save_btn.clicked.connect(self._on_save)
        footer.addWidget(save_btn)

        cancel_btn = QPushButton("Cancel", self)
        cancel_btn.clicked.connect(self.reject)
        footer.addWidget(cancel_btn)

        root_layout.addLayout(footer)

    def _build_appearance_tab(self) -> None:
        tab = QWidget(self.tabs)
        form = QFormLayout(tab)

        self.theme_cb = QComboBox(tab)
        self.theme_cb.addItems(list(UI_THEMES.keys()))
        self.theme_cb.setCurrentText(self._working.ui_theme)
        form.addRow("UI Theme:", self.theme_cb)

        self.font_cb = QComboBox(tab)
        self.font_cb.setEditable(True)
        self.font_cb.addItems(["Courier New", "Consolas", "DejaVu Sans Mono", "Menlo", "Monaco"])
        self.font_cb.setCurrentText(self._working.font_family)
        form.addRow("Alignment Font Family:", self.font_cb)

        self.font_size_sb = QSpinBox(tab)
        self.font_size_sb.setRange(7, 24)
        self.font_size_sb.setValue(self._working.font_size)
        form.addRow("Base Font Size (pt):", self.font_size_sb)

        scale_row = QHBoxLayout()
        self.ui_scale_sb = QDoubleSpinBox(tab)
        self.ui_scale_sb.setRange(0.75, 3.0)
        self.ui_scale_sb.setSingleStep(0.05)
        self.ui_scale_sb.setValue(self._working.ui_scale)
        scale_row.addWidget(self.ui_scale_sb)

        self.auto_hidpi_chk = QCheckBox("Auto-detect HiDPI scaling", tab)
        self.auto_hidpi_chk.setChecked(self._working.auto_hidpi)
        scale_row.addWidget(self.auto_hidpi_chk)
        scale_row.addStretch(1)
        form.addRow("UI Scale:", scale_row)

        self.cell_w_sb = QSpinBox(tab)
        self.cell_w_sb.setRange(8, 28)
        self.cell_w_sb.setValue(self._working.default_cell_w)
        form.addRow("Default Cell Width (px):", self.cell_w_sb)

        self.cell_h_sb = QSpinBox(tab)
        self.cell_h_sb.setRange(14, 36)
        self.cell_h_sb.setValue(self._working.default_cell_h)
        form.addRow("Default Cell Height (px):", self.cell_h_sb)

        self.shade_cb = QComboBox(tab)
        self.shade_cb.addItems(["Color", "Identity", "Conservation", "Dots"])
        self.shade_cb.setCurrentText(self._working.default_shade_mode)
        form.addRow("Default Shading Mode:", self.shade_cb)

        self.thresh_sb = QDoubleSpinBox(tab)
        self.thresh_sb.setRange(0.30, 1.00)
        self.thresh_sb.setSingleStep(0.05)
        self.thresh_sb.setValue(self._working.consensus_threshold)
        form.addRow("Consensus Threshold:", self.thresh_sb)

        self.tabs.addTab(tab, "Appearance")

    def _build_colors_tab(self) -> None:
        tab = QWidget(self.tabs)
        form = QFormLayout(tab)

        self.nuc_cb = QComboBox(tab)
        self.nuc_cb.addItems(list(NUC_COLOR_SCHEMES.keys()))
        self.nuc_cb.setCurrentText(self._working.nuc_scheme)
        form.addRow("Nucleotide Palette:", self.nuc_cb)

        self.aa_cb = QComboBox(tab)
        self.aa_cb.addItems(list(AA_COLOR_SCHEMES.keys()))
        self.aa_cb.setCurrentText(self._working.aa_scheme)
        form.addRow("Amino Acid Palette:", self.aa_cb)

        self.tabs.addTab(tab, "Color Schemes")

    def _build_tools_tab(self) -> None:
        tab = QWidget(self.tabs)
        form = QFormLayout(tab)
        self._tool_edits: dict[str, QLineEdit] = {}

        for key in EXTERNAL_TOOL_KEYS:
            row = QHBoxLayout()
            edit = QLineEdit(self._working.tool_paths.get(key, ""), tab)
            if key == "viennarna":
                edit.setPlaceholderText("Path to ViennaRNA folder or RNAfold executable")
                edit.setToolTip(
                    "Point to the ViennaRNA Package install/bin folder or directly to RNAfold "
                    "(RNAalifold, RNAcofold, and RNAplot are resolved from the same directory)."
                )
            self._tool_edits[key] = edit
            row.addWidget(edit, stretch=1)
            btn = QPushButton("Browse...", tab)
            btn.clicked.connect(lambda _checked=False, k=key: self._browse_tool(k))
            row.addWidget(btn)
            form.addRow(f"{key}:", row)

        self.ncbi_email_edit = QLineEdit(self._working.ncbi_email, tab)
        form.addRow("NCBI Contact Email:", self.ncbi_email_edit)

        self.ncbi_key_edit = QLineEdit(self._working.ncbi_api_key, tab)
        form.addRow("NCBI API Key (optional):", self.ncbi_key_edit)

        self.verify_ssl_chk = QCheckBox("Verify HTTPS/SSL certificates", tab)
        self.verify_ssl_chk.setChecked(self._working.verify_ssl)
        form.addRow("", self.verify_ssl_chk)

        self.tabs.addTab(tab, "External Tools & APIs")

    def _browse_tool(self, key: str) -> None:
        path, _ = QFileDialog.getOpenFileName(self, f"Select {key} executable")
        if path:
            self._tool_edits[key].setText(path)

    def _build_shortcuts_tab(self) -> None:
        tab = QWidget(self.tabs)
        layout = QVBoxLayout(tab)

        ctrl_row = QHBoxLayout()
        self._kb_filter_edit = QLineEdit(tab)
        self._kb_filter_edit.setPlaceholderText("Filter actions or shortcuts...")
        self._kb_filter_edit.setClearButtonEnabled(True)
        self._kb_filter_edit.textChanged.connect(self._filter_shortcut_tree)
        ctrl_row.addWidget(self._kb_filter_edit, stretch=1)

        btn_expand = QPushButton("Expand All", tab)
        btn_expand.clicked.connect(lambda: self._kb_tree.expandAll())
        ctrl_row.addWidget(btn_expand)

        btn_collapse = QPushButton("Collapse All", tab)
        btn_collapse.clicked.connect(lambda: self._kb_tree.collapseAll())
        ctrl_row.addWidget(btn_collapse)

        btn_clear = QPushButton("Clear Selected", tab)
        btn_clear.clicked.connect(self._clear_selected_shortcut)
        ctrl_row.addWidget(btn_clear)
        layout.addLayout(ctrl_row)

        self._kb_tree = QTreeWidget(tab)
        self._kb_tree.setColumnCount(2)
        self._kb_tree.setHeaderLabels(["Action", "Shortcut (e.g. Ctrl+S; blank = none)"])
        self._kb_tree.setAlternatingRowColors(True)
        self._kb_tree.setRootIsDecorated(True)
        self._kb_tree.header().setStretchLastSection(True)

        self._kb_items: dict[str, QTreeWidgetItem] = {}
        self._kb_action_ids: list[str] = []

        for group_name, action_ids in ACTION_GROUPS:
            group_item = QTreeWidgetItem(self._kb_tree, [group_name, ""])
            group_item.setFlags(group_item.flags() & ~Qt.ItemFlag.ItemIsEditable)
            f = group_item.font(0)
            f.setBold(True)
            group_item.setFont(0, f)

            for act_id in action_ids:
                if act_id not in ACTION_LABELS:
                    continue
                self._kb_action_ids.append(act_id)
                tk_seq = self._working.keybindings.get(act_id, DEFAULT_KEYBINDINGS.get(act_id, ""))
                portable = tk_shortcut_to_portable(tk_seq) if tk_seq else ""
                child = QTreeWidgetItem(group_item, [ACTION_LABELS[act_id], portable])
                child.setData(0, Qt.ItemDataRole.UserRole, act_id)
                child.setFlags(child.flags() | Qt.ItemFlag.ItemIsEditable)
                self._kb_items[act_id] = child

            # Keep File & Edit expanded by default so the list stays compact
            group_item.setExpanded(group_name in ("File", "Edit"))

        self._kb_tree.itemDoubleClicked.connect(self._on_kb_item_double_clicked)
        self._kb_tree.resizeColumnToContents(0)
        layout.addWidget(self._kb_tree, stretch=1)
        self.tabs.addTab(tab, "Keyboard Shortcuts")

    def _on_kb_item_double_clicked(self, item: QTreeWidgetItem, _col: int) -> None:
        if item.data(0, Qt.ItemDataRole.UserRole):
            self._kb_tree.editItem(item, 1)

    def _clear_selected_shortcut(self) -> None:
        item = self._kb_tree.currentItem()
        if item is not None and item.data(0, Qt.ItemDataRole.UserRole):
            item.setText(1, "")

    def _filter_shortcut_tree(self, query: str) -> None:
        needle = query.strip().lower()
        for i in range(self._kb_tree.topLevelItemCount()):
            group_item = self._kb_tree.topLevelItem(i)
            any_visible = False
            for j in range(group_item.childCount()):
                child = group_item.child(j)
                text_match = (
                    not needle
                    or needle in child.text(0).lower()
                    or needle in child.text(1).lower()
                )
                child.setHidden(not text_match)
                if text_match:
                    any_visible = True
            group_item.setHidden(not any_visible)
            if needle and any_visible:
                group_item.setExpanded(True)

    def _on_reset_all(self) -> None:
        self._working = UserPreferences()
        self.theme_cb.setCurrentText(self._working.ui_theme)
        self.font_cb.setCurrentText(self._working.font_family)
        self.font_size_sb.setValue(self._working.font_size)
        self.ui_scale_sb.setValue(self._working.ui_scale)
        self.auto_hidpi_chk.setChecked(self._working.auto_hidpi)
        self.cell_w_sb.setValue(self._working.default_cell_w)
        self.cell_h_sb.setValue(self._working.default_cell_h)
        self.shade_cb.setCurrentText(self._working.default_shade_mode)
        self.thresh_sb.setValue(self._working.consensus_threshold)
        self.nuc_cb.setCurrentText(self._working.nuc_scheme)
        self.aa_cb.setCurrentText(self._working.aa_scheme)
        for k, ed in self._tool_edits.items():
            ed.setText("")
        self.ncbi_email_edit.setText("")
        self.ncbi_key_edit.setText("")
        self.verify_ssl_chk.setChecked(True)
        for act_id in self._kb_action_ids:
            item = self._kb_items.get(act_id)
            if item is not None:
                default_tk = DEFAULT_KEYBINDINGS.get(act_id, "")
                item.setText(1, tk_shortcut_to_portable(default_tk) if default_tk else "")

    def _on_save(self) -> None:
        new_bindings: dict[str, str] = {}
        for act_id in self._kb_action_ids:
            item = self._kb_items.get(act_id)
            raw = item.text(1).strip() if item is not None else ""
            new_bindings[act_id] = portable_to_tk_shortcut(raw) if raw else ""

        conflicts = detect_shortcut_conflicts(new_bindings)
        if conflicts:
            first_seq, acts = next(iter(conflicts.items()))
            names = ", ".join(ACTION_LABELS.get(a, a) for a in acts)
            QMessageBox.warning(
                self,
                "Duplicate Shortcut Conflict",
                f"Shortcut '{tk_shortcut_to_portable(first_seq)}' is assigned to multiple actions:\n{names}",
            )
            return

        self._working.ui_theme = self.theme_cb.currentText()
        self._working.font_family = self.font_cb.currentText().strip() or "Courier New"
        self._working.font_size = int(self.font_size_sb.value())
        self._working.ui_scale = float(self.ui_scale_sb.value())
        self._working.auto_hidpi = bool(self.auto_hidpi_chk.isChecked())
        self._working.default_cell_w = int(self.cell_w_sb.value())
        self._working.default_cell_h = int(self.cell_h_sb.value())
        self._working.default_shade_mode = self.shade_cb.currentText()
        self._working.consensus_threshold = float(self.thresh_sb.value())
        self._working.nuc_scheme = self.nuc_cb.currentText()
        self._working.aa_scheme = self.aa_cb.currentText()
        for k, ed in self._tool_edits.items():
            self._working.tool_paths[k] = ed.text().strip()
        self._working.ncbi_email = self.ncbi_email_edit.text().strip()
        self._working.ncbi_api_key = self.ncbi_key_edit.text().strip()
        self._working.verify_ssl = bool(self.verify_ssl_chk.isChecked())
        self._working.keybindings = new_bindings

        save_preferences(self._working)
        if self._on_apply is not None:
            self._on_apply(self._working.clone())
        self.accept()
