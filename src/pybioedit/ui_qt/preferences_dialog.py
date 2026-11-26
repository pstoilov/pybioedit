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
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..config.keybindings import (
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
        self.shade_cb.addItems(["Color", "Identity", "Dots"])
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
        self._kb_table = QTableWidget(len(ACTION_LABELS), 2, tab)
        self._kb_table.setHorizontalHeaderLabels(["Action", "Shortcut (e.g. Ctrl+S)"])
        self._kb_table.horizontalHeader().setStretchLastSection(True)
        self._kb_action_ids = list(ACTION_LABELS.keys())

        for row_idx, act_id in enumerate(self._kb_action_ids):
            lbl_item = QTableWidgetItem(ACTION_LABELS[act_id])
            lbl_item.setFlags(lbl_item.flags() & ~Qt.ItemFlag.ItemIsEditable)
            tk_seq = self._working.keybindings.get(act_id, DEFAULT_KEYBINDINGS[act_id])
            seq_item = QTableWidgetItem(tk_shortcut_to_portable(tk_seq))
            self._kb_table.setItem(row_idx, 0, lbl_item)
            self._kb_table.setItem(row_idx, 1, seq_item)

        self._kb_table.resizeColumnToContents(0)
        layout.addWidget(self._kb_table)
        self.tabs.addTab(tab, "Keyboard Shortcuts")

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
        for row_idx, act_id in enumerate(self._kb_action_ids):
            item = self._kb_table.item(row_idx, 1)
            if item is not None:
                item.setText(tk_shortcut_to_portable(DEFAULT_KEYBINDINGS[act_id]))

    def _on_save(self) -> None:
        new_bindings: dict[str, str] = {}
        for row_idx, act_id in enumerate(self._kb_action_ids):
            item = self._kb_table.item(row_idx, 1)
            raw = item.text().strip() if item is not None else ""
            tk_seq = portable_to_tk_shortcut(raw) if raw else DEFAULT_KEYBINDINGS[act_id]
            new_bindings[act_id] = tk_seq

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
