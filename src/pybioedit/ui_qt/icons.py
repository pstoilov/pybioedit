"""Centralized QtAwesome (MDI6) icon registry and theme-aware QIcon loader."""

from __future__ import annotations

from typing import Any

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


def get_qicon(
    action_key: str,
    color: str = "#263238",
    color_disabled: str = "#90a4ae",
) -> Any:
    """Return a theme-tinted QIcon via QtAwesome, falling back to an empty QIcon if unavailable."""
    from PySide6.QtGui import QIcon

    icon_name = QT_ICON_MAP.get(action_key, action_key)
    try:
        import qtawesome as qta

        return qta.icon(icon_name, color=color, color_disabled=color_disabled)
    except Exception:
        return QIcon()
