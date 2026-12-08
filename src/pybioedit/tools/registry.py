"""Tool binary discovery and plugin registry for local CLI and online API tools."""

from __future__ import annotations

import os
from pathlib import Path
import shutil
import sys

from .base import BaseToolPlugin

DEFAULT_TOOL_ALIASES: dict[str, tuple[str, ...]] = {
    "mafft": ("mafft", "mafft.bat", "mafft.exe"),
    "muscle": ("muscle", "muscle.exe"),
    "clustalo": ("clustalo", "clustalo.exe", "clustal-omega", "clustal-omega.exe"),
    "blastn": ("blastn", "blastn.exe"),
    "blastp": ("blastp", "blastp.exe"),
    "blastx": ("blastx", "blastx.exe"),
    "tblastn": ("tblastn", "tblastn.exe"),
    "tblastx": ("tblastx", "tblastx.exe"),
    "makeblastdb": ("makeblastdb", "makeblastdb.exe"),
    "primer3_core": ("primer3_core", "primer3_core.exe", "primer3", "primer3.exe"),
    "plannotate": ("plannotate", "plannotate.exe", "plannotate.bat"),
    "viennarna": ("RNAfold", "RNAfold.exe", "rnafold", "rnafold.exe"),
    "rnafold": ("RNAfold", "RNAfold.exe", "rnafold", "rnafold.exe"),
    "rnaalifold": ("RNAalifold", "RNAalifold.exe", "rnaalifold", "rnaalifold.exe"),
    "rnacofold": ("RNAcofold", "RNAcofold.exe", "rnacofold", "rnacofold.exe"),
    "rnaplot": ("RNAplot", "RNAplot.exe", "rnaplot", "rnaplot.exe"),
}


def get_external_bin_dir() -> Path:
    """Return the package directory reserved for bundled external binaries."""
    meipass = getattr(sys, "_MEIPASS", None)
    if meipass:
        bundled = Path(meipass) / "pybioedit" / "bin"
        if bundled.is_dir():
            return bundled
    return Path(__file__).resolve().parent.parent / "bin"


def _is_runnable_binary(path: Path) -> bool:
    if not path.is_file():
        return False
    if path.name in ("README.md", ".gitkeep"):
        return False
    if os.name == "nt":
        return path.suffix.lower() in (".exe", ".bat", ".cmd", ".com")
    return os.access(path, os.X_OK)


def find_tool_executable(
    tool_name: str,
    configured_path: str = "",
    aliases: tuple[str, ...] | None = None,
) -> str | None:
    """Locate a CLI executable: user preference path -> pybioedit/bin -> system PATH."""
    key = tool_name.strip().lower()
    cand_aliases = aliases or DEFAULT_TOOL_ALIASES.get(
        key, (key, f"{key}.exe", f"{key}.bat")
    )

    if configured_path and configured_path.strip():
        cand = Path(configured_path.strip()).expanduser()
        if cand.is_dir():
            for d in (cand, cand / "bin"):
                if not d.is_dir():
                    continue
                for alias in cand_aliases:
                    hit = d / alias
                    if _is_runnable_binary(hit):
                        return str(hit.resolve())
        elif cand.is_file():
            return str(cand.resolve())
        resolved_from_path = shutil.which(configured_path.strip())
        if resolved_from_path:
            return resolved_from_path

    bin_dir = get_external_bin_dir()
    search_dirs: list[Path] = [
        bin_dir,
        bin_dir / "windows",
        bin_dir / "linux",
        bin_dir / "macos",
    ]
    if bin_dir.is_dir():
        for sub in sorted(bin_dir.iterdir()):
            if sub.is_dir() and sub not in search_dirs:
                search_dirs.append(sub)

    for directory in search_dirs:
        if not directory.is_dir():
            continue
        for alias in cand_aliases:
            candidate = directory / alias
            if _is_runnable_binary(candidate):
                return str(candidate)
        for entry in sorted(directory.iterdir()):
            if not _is_runnable_binary(entry):
                continue
            low = entry.name.lower()
            if low.startswith(key) or (key == "clustalo" and "clustal" in low):
                return str(entry)

    for alias in cand_aliases:
        found = shutil.which(alias)
        if found:
            return found
    return shutil.which(tool_name)


class ToolRegistry:
    """Central registry mapping tool_id -> BaseToolPlugin instance."""

    def __init__(self) -> None:
        self._plugins: dict[str, BaseToolPlugin] = {}

    def register(self, plugin: BaseToolPlugin) -> None:
        self._plugins[plugin.tool_id] = plugin

    def get(self, tool_id: str) -> BaseToolPlugin | None:
        return self._plugins.get(tool_id)

    def all_plugins(self) -> list[BaseToolPlugin]:
        return list(self._plugins.values())

    def local_plugins(self) -> list[BaseToolPlugin]:
        return [p for p in self._plugins.values() if not p.is_remote]

    def remote_plugins(self) -> list[BaseToolPlugin]:
        return [p for p in self._plugins.values() if p.is_remote]
