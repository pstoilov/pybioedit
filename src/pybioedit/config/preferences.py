"""Persistent user preferences for appearance, color palettes, external tools, and shortcuts."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import json
import os
from pathlib import Path

from .keybindings import ACTION_LABELS, DEFAULT_KEYBINDINGS, validate_tk_shortcut
from .themes import (
    AA_COLOR_SCHEMES,
    DEFAULT_FEATURE_COLORS,
    NUC_COLOR_SCHEMES,
    UI_THEMES,
)

EXTERNAL_TOOL_KEYS: tuple[str, ...] = (
    "clustalo",
    "mafft",
    "muscle",
    "blastn",
    "makeblastdb",
    "primer3_core",
    "plannotate",
    "viennarna",
)

MAX_RECENT_FILES: int = 12


def get_preferences_path() -> Path:
    """Return platform-appropriate path to PyBioEdit preferences JSON file."""
    override_dir = os.environ.get("PYBIOEDIT_CONFIG_DIR", "").strip()
    if override_dir:
        base = Path(override_dir)
    else:
        base = Path.home() / ".pybioedit"
    return base / "preferences.json"


@dataclass
class UserPreferences:
    """Serializable user configuration persisted across PyBioEdit sessions."""

    schema_version: int = 1
    ui_theme: str = "Classic Light"
    font_family: str = "Courier New"
    font_size: int = 10
    ui_scale: float = 1.0
    auto_hidpi: bool = True
    default_cell_w: int = 14
    default_cell_h: int = 22
    default_shade_mode: str = "Color"
    consensus_threshold: float = 0.70

    nuc_scheme: str = "ABI Sanger"
    custom_nuc_colors: dict[str, tuple[str, str]] = field(default_factory=dict)
    aa_scheme: str = "ClustalX / Chemical"
    custom_aa_colors: dict[str, tuple[str, str]] = field(default_factory=dict)
    feature_colors: dict[str, str] = field(
        default_factory=lambda: dict(DEFAULT_FEATURE_COLORS)
    )

    tool_paths: dict[str, str] = field(
        default_factory=lambda: {k: "" for k in EXTERNAL_TOOL_KEYS}
    )
    ncbi_email: str = ""
    ncbi_api_key: str = ""
    verify_ssl: bool = True

    keybindings: dict[str, str] = field(
        default_factory=lambda: dict(DEFAULT_KEYBINDINGS)
    )
    recent_files: list[str] = field(default_factory=list)

    def add_recent_file(self, path: str, max_items: int = MAX_RECENT_FILES) -> bool:
        """Record `path` at the top of `recent_files` (deduplicated, capped at `max_items`)."""
        raw = str(path or "").strip()
        if not raw:
            return False
        norm = os.path.abspath(os.path.expanduser(raw))
        limit = max(1, int(max_items))
        new_list = [norm] + [p for p in self.recent_files if os.path.abspath(os.path.expanduser(p)) != norm]
        self.recent_files = new_list[:limit]
        return True

    def clear_recent_files(self) -> None:
        self.recent_files = []

    def resolved_ui_theme(self) -> dict[str, str]:
        return dict(UI_THEMES.get(self.ui_theme, UI_THEMES["Classic Light"]))

    def resolved_nuc_colors(self) -> dict[str, tuple[str, str]]:
        scheme_name = self.nuc_scheme
        if "dark" in (self.ui_theme or "").lower() and scheme_name == "ABI Sanger":
            scheme_name = "Dark Mode Neon"
        base = dict(NUC_COLOR_SCHEMES.get(scheme_name, NUC_COLOR_SCHEMES["ABI Sanger"]))
        for k, pair in self.custom_nuc_colors.items():
            if isinstance(pair, (list, tuple)) and len(pair) == 2:
                base[k.upper()] = (str(pair[0]), str(pair[1]))
        return base

    def resolved_aa_colors(self) -> dict[str, tuple[str, str]]:
        scheme_name = self.aa_scheme
        if "dark" in (self.ui_theme or "").lower() and scheme_name == "ClustalX / Chemical":
            scheme_name = "Dark Mode ClustalX"
        base = dict(
            AA_COLOR_SCHEMES.get(scheme_name, AA_COLOR_SCHEMES["ClustalX / Chemical"])
        )
        for k, pair in self.custom_aa_colors.items():
            if isinstance(pair, (list, tuple)) and len(pair) == 2:
                base[k.upper()] = (str(pair[0]), str(pair[1]))
        return base

    def get_tool_path(self, tool_name: str) -> str:
        return self.tool_paths.get(tool_name.strip().lower(), "").strip()

    def clone(self) -> UserPreferences:
        return UserPreferences(
            schema_version=self.schema_version,
            ui_theme=self.ui_theme,
            font_family=self.font_family,
            font_size=self.font_size,
            ui_scale=self.ui_scale,
            auto_hidpi=self.auto_hidpi,
            default_cell_w=self.default_cell_w,
            default_cell_h=self.default_cell_h,
            default_shade_mode=self.default_shade_mode,
            consensus_threshold=self.consensus_threshold,
            nuc_scheme=self.nuc_scheme,
            custom_nuc_colors={k: (v[0], v[1]) for k, v in self.custom_nuc_colors.items()},
            aa_scheme=self.aa_scheme,
            custom_aa_colors={k: (v[0], v[1]) for k, v in self.custom_aa_colors.items()},
            feature_colors=dict(self.feature_colors),
            tool_paths=dict(self.tool_paths),
            ncbi_email=self.ncbi_email,
            ncbi_api_key=self.ncbi_api_key,
            verify_ssl=self.verify_ssl,
            keybindings=dict(self.keybindings),
            recent_files=list(self.recent_files),
        )

    def to_dict(self) -> dict:
        raw = asdict(self)
        raw["custom_nuc_colors"] = {
            k: list(v) for k, v in self.custom_nuc_colors.items()
        }
        raw["custom_aa_colors"] = {
            k: list(v) for k, v in self.custom_aa_colors.items()
        }
        return raw

    @classmethod
    def from_dict(cls, data: dict) -> UserPreferences:
        prefs = cls()
        if not isinstance(data, dict):
            return prefs

        if data.get("ui_theme") in UI_THEMES:
            prefs.ui_theme = data["ui_theme"]
        if isinstance(data.get("font_family"), str) and data["font_family"].strip():
            prefs.font_family = data["font_family"].strip()
        if isinstance(data.get("font_size"), int):
            prefs.font_size = max(7, min(20, data["font_size"]))
        if isinstance(data.get("ui_scale"), (int, float)):
            prefs.ui_scale = max(0.75, min(3.0, float(data["ui_scale"])))
        if isinstance(data.get("auto_hidpi"), bool):
            prefs.auto_hidpi = data["auto_hidpi"]
        if isinstance(data.get("default_cell_w"), int):
            prefs.default_cell_w = max(8, min(28, data["default_cell_w"]))
        if isinstance(data.get("default_cell_h"), int):
            prefs.default_cell_h = max(14, min(36, data["default_cell_h"]))
        if data.get("default_shade_mode") in ("Color", "Identity", "Conservation", "Dots"):
            prefs.default_shade_mode = data["default_shade_mode"]
        if isinstance(data.get("consensus_threshold"), (int, float)):
            prefs.consensus_threshold = max(0.1, min(1.0, float(data["consensus_threshold"])))

        if data.get("nuc_scheme") in NUC_COLOR_SCHEMES:
            prefs.nuc_scheme = data["nuc_scheme"]
        if isinstance(data.get("custom_nuc_colors"), dict):
            for k, v in data["custom_nuc_colors"].items():
                if isinstance(v, (list, tuple)) and len(v) == 2:
                    prefs.custom_nuc_colors[str(k).upper()] = (str(v[0]), str(v[1]))

        if data.get("aa_scheme") in AA_COLOR_SCHEMES:
            prefs.aa_scheme = data["aa_scheme"]
        if isinstance(data.get("custom_aa_colors"), dict):
            for k, v in data["custom_aa_colors"].items():
                if isinstance(v, (list, tuple)) and len(v) == 2:
                    prefs.custom_aa_colors[str(k).upper()] = (str(v[0]), str(v[1]))

        if isinstance(data.get("feature_colors"), dict):
            for k, v in data["feature_colors"].items():
                if isinstance(v, str) and v.startswith("#"):
                    prefs.feature_colors[str(k)] = v

        if isinstance(data.get("tool_paths"), dict):
            for k in EXTERNAL_TOOL_KEYS:
                val = data["tool_paths"].get(k)
                if isinstance(val, str):
                    prefs.tool_paths[k] = val.strip()

        if isinstance(data.get("ncbi_email"), str):
            prefs.ncbi_email = data["ncbi_email"].strip()
        if isinstance(data.get("ncbi_api_key"), str):
            prefs.ncbi_api_key = data["ncbi_api_key"].strip()
        if isinstance(data.get("verify_ssl"), bool):
            prefs.verify_ssl = data["verify_ssl"]

        if isinstance(data.get("keybindings"), dict):
            for act, seq in data["keybindings"].items():
                if act in ACTION_LABELS and isinstance(seq, str):
                    stripped = seq.strip()
                    if stripped == "":
                        prefs.keybindings[act] = ""
                    elif validate_tk_shortcut(stripped):
                        prefs.keybindings[act] = stripped

        if isinstance(data.get("recent_files"), list):
            seen: set[str] = set()
            cleaned: list[str] = []
            for item in data["recent_files"]:
                if isinstance(item, str) and item.strip():
                    norm = os.path.abspath(os.path.expanduser(item.strip()))
                    if norm not in seen:
                        seen.add(norm)
                        cleaned.append(norm)
            prefs.recent_files = cleaned[:MAX_RECENT_FILES]

        return prefs


def load_preferences(path: Path | None = None) -> UserPreferences:
    """Load UserPreferences from JSON on disk, returning defaults if missing or unreadable."""
    target = path if path is not None else get_preferences_path()
    try:
        if target.is_file():
            data = json.loads(target.read_text(encoding="utf-8"))
            return UserPreferences.from_dict(data)
    except Exception:
        pass
    return UserPreferences()


def save_preferences(prefs: UserPreferences, path: Path | None = None) -> Path:
    """Persist UserPreferences as formatted JSON and return the written path."""
    target = path if path is not None else get_preferences_path()
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(prefs.to_dict(), indent=2), encoding="utf-8")
    return target
