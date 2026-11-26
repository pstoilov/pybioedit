"""Configuration, themes, and keyboard shortcut management."""

from .keybindings import (
    ACTION_LABELS,
    DEFAULT_KEYBINDINGS,
    detect_shortcut_conflicts,
    format_shortcut_display,
    portable_to_tk_shortcut,
    tk_shortcut_to_portable,
    validate_tk_shortcut,
)
from .preferences import (
    EXTERNAL_TOOL_KEYS,
    UserPreferences,
    get_preferences_path,
    load_preferences,
    save_preferences,
)
from .themes import (
    AA_COLOR_SCHEMES,
    DEFAULT_FEATURE_COLORS,
    NUC_COLOR_SCHEMES,
    UI_THEMES,
)

__all__ = [
    "AA_COLOR_SCHEMES",
    "ACTION_LABELS",
    "DEFAULT_FEATURE_COLORS",
    "DEFAULT_KEYBINDINGS",
    "EXTERNAL_TOOL_KEYS",
    "NUC_COLOR_SCHEMES",
    "UI_THEMES",
    "UserPreferences",
    "detect_shortcut_conflicts",
    "format_shortcut_display",
    "portable_to_tk_shortcut",
    "tk_shortcut_to_portable",
    "get_preferences_path",
    "load_preferences",
    "save_preferences",
    "validate_tk_shortcut",
]
