"""Centralized QtAwesome (MDI6) icon registry and dark/light theme-aware QIcon loader."""

from __future__ import annotations

from typing import Any

from ..config.themes import UI_THEMES

# Semantic action key -> QtAwesome Material Design Icons 6 identifier
QT_ICON_MAP: dict[str, str] = {
    "file.new": "mdi6.file-plus-outline",
    "file.open": "mdi6.folder-open-outline",
    "file.save": "mdi6.content-save-outline",
    "file.export": "mdi6.export",
    "edit.undo": "mdi6.undo",
    "edit.redo": "mdi6.redo",
    "edit.cut": "mdi6.content-cut",
    "edit.copy": "mdi6.content-copy",
    "edit.paste": "mdi6.content-paste",
    "edit.delete": "mdi6.trash-can-outline",
    "edit.lock": "mdi6.lock-outline",
    "view.zoom_in": "mdi6.magnify-plus-outline",
    "view.zoom_out": "mdi6.magnify-minus-outline",
    "seq.edit": "mdi6.dna",
    "seq.map": "mdi6.circle-slice-8",
    "seq.primers": "mdi6.target",
    "seq.features": "mdi6.format-list-bulleted",
    "tool.contig": "mdi6.source-merge",
    "tool.blast": "mdi6.magnify-scan",
    "tool.ucsc": "mdi6.earth",
    "tool.trace": "mdi6.chart-bell-curve-cumulative",
    "tool.variants": "mdi6.microscope",
    "app.preferences": "mdi6.cog-outline",
}

LIGHT_ICON_COLORS: tuple[str, str] = ("#263238", "#90a4ae")
DARK_ICON_COLORS: tuple[str, str] = ("#eceff1", "#78909c")


def _hex_is_dark(hex_color: str) -> bool:
    s = (hex_color or "").strip().lstrip("#")
    if len(s) != 6:
        return False
    try:
        r, g, b = int(s[0:2], 16), int(s[2:4], 16), int(s[4:6], 16)
    except ValueError:
        return False
    return (0.299 * r + 0.587 * g + 0.114 * b) < 128.0


def is_dark_ui_theme(theme_name: str | None = None) -> bool:
    """Return True if the selected PyBioEdit UI theme or active OS Qt palette is dark."""
    if theme_name:
        if "dark" in theme_name.lower():
            return True
        theme = UI_THEMES.get(theme_name)
        if theme is not None:
            return _hex_is_dark(theme.get("canvas_bg", "#ffffff"))
    try:
        from PySide6.QtGui import QPalette
        from PySide6.QtWidgets import QApplication

        app = QApplication.instance()
        if app is not None:
            win_col = app.palette().color(QPalette.ColorRole.Window)
            if win_col.isValid() and win_col.lightness() < 128:
                return True
    except Exception:
        pass
    return False


def resolve_icon_colors(theme_name: str | None = None) -> tuple[str, str]:
    """Return (active_hex, disabled_hex) with high contrast for the current light or dark theme."""
    return DARK_ICON_COLORS if is_dark_ui_theme(theme_name) else LIGHT_ICON_COLORS


def apply_qt_theme_palette(app: Any, theme_name: str | None) -> None:
    """Apply a dark QPalette when BioEdit Dark is chosen, or restore default palette for light themes."""
    try:
        from PySide6.QtGui import QColor, QPalette
    except Exception:
        return

    if app is None:
        return

    dark_qss = """
        QMenuBar {
            background-color: #25262a;
            color: #eceff1;
        }
        QMenuBar::item {
            background-color: transparent;
            color: #eceff1;
            padding: 4px 8px;
        }
        QMenuBar::item:selected, QMenuBar::item:pressed {
            background-color: #1976d2;
            color: #ffffff;
        }
        QMenuBar::item:disabled {
            color: #78909c;
        }
        QMenu {
            background-color: #25262a;
            color: #eceff1;
            border: 1px solid #3c3f46;
        }
        QMenu::item {
            background-color: transparent;
            color: #eceff1;
            padding: 5px 24px 5px 12px;
        }
        QMenu::item:selected {
            background-color: #1976d2;
            color: #ffffff;
        }
        QMenu::item:disabled {
            color: #78909c;
        }
        QMenu::separator {
            height: 1px;
            background: #3c3f46;
            margin: 4px 8px;
        }
        QToolBar {
            background-color: #25262a;
            color: #eceff1;
            border-bottom: 1px solid #3c3f46;
        }
        QToolButton {
            color: #eceff1;
        }
        QToolTip {
            background-color: #2c2f36;
            color: #eceff1;
            border: 1px solid #546e7a;
        }
    """

    if theme_name and "dark" in theme_name.lower():
        try:
            app.setStyle("Fusion")
        except Exception:
            pass
        pal = QPalette()
        pal.setColor(QPalette.ColorRole.Window, QColor("#25262a"))
        pal.setColor(QPalette.ColorRole.WindowText, QColor("#eceff1"))
        pal.setColor(QPalette.ColorRole.Base, QColor("#1e1f22"))
        pal.setColor(QPalette.ColorRole.AlternateBase, QColor("#2b2d30"))
        pal.setColor(QPalette.ColorRole.ToolTipBase, QColor("#2c2f36"))
        pal.setColor(QPalette.ColorRole.ToolTipText, QColor("#eceff1"))
        pal.setColor(QPalette.ColorRole.Text, QColor("#eceff1"))
        pal.setColor(QPalette.ColorRole.Button, QColor("#2c2f36"))
        pal.setColor(QPalette.ColorRole.ButtonText, QColor("#eceff1"))
        pal.setColor(QPalette.ColorRole.BrightText, QColor("#ff8a80"))
        pal.setColor(QPalette.ColorRole.Highlight, QColor("#1976d2"))
        pal.setColor(QPalette.ColorRole.HighlightedText, QColor("#ffffff"))
        pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.WindowText, QColor("#78909c"))
        pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Text, QColor("#78909c"))
        pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.ButtonText, QColor("#78909c"))
        app.setPalette(pal)
        try:
            app.setStyleSheet(dark_qss)
        except Exception:
            pass
    else:
        # Restore the style's standard palette and clear dark stylesheet
        try:
            app.setStyleSheet("")
            app.setPalette(app.style().standardPalette())
        except Exception:
            pass


def get_qicon(
    action_key: str,
    color: str | None = None,
    color_disabled: str | None = None,
    theme_name: str | None = None,
) -> Any:
    """Return a theme-tinted QIcon via QtAwesome, falling back to an empty QIcon if unavailable."""
    from PySide6.QtGui import QIcon

    if color is None or color_disabled is None:
        auto_c, auto_dis = resolve_icon_colors(theme_name)
        color = color or auto_c
        color_disabled = color_disabled or auto_dis

    icon_name = QT_ICON_MAP.get(action_key, action_key)
    try:
        import qtawesome as qta

        return qta.icon(icon_name, color=color, color_disabled=color_disabled)
    except Exception:
        return QIcon()
