"""Toolkit-agnostic HiDPI scaling detection for Linux/Wayland, X11, and desktop displays."""

from __future__ import annotations

import os
import re
import shutil
import subprocess


def detect_display_dpi_scale() -> float:
    """Detect display scaling factor on Linux/Wayland/X11 (1.0 = standard 96 DPI)."""
    env_override = os.environ.get("PYBIOEDIT_UI_SCALE", "").strip()
    if env_override:
        try:
            return max(0.75, min(3.0, float(env_override)))
        except ValueError:
            pass

    for var in ("GDK_SCALE", "QT_SCALE_FACTOR"):
        raw = os.environ.get(var, "").strip()
        if raw:
            try:
                val = float(raw)
                if 0.75 <= val <= 3.0 and abs(val - 1.0) > 1e-3:
                    return val
            except ValueError:
                pass

    if os.environ.get("DISPLAY") and shutil.which("xrdb"):
        try:
            proc = subprocess.run(
                ["xrdb", "-query"],
                capture_output=True,
                text=True,
                timeout=1.5,
            )
            if proc.returncode == 0:
                m = re.search(r"Xft\.dpi:\s*([0-9]+(?:\.[0-9]+)?)", proc.stdout)
                if m:
                    dpi = float(m.group(1))
                    if dpi > 96.0:
                        return max(1.0, min(3.0, round(dpi / 96.0, 2)))
        except Exception:
            pass

    return 1.0


def resolve_effective_scale(ui_scale: float = 1.0, auto_hidpi: bool = True) -> float:
    """Combine user `ui_scale` with optional automatic HiDPI display detection."""
    base_ui = max(0.75, min(3.0, float(ui_scale)))
    if os.environ.get("PYBIOEDIT_UI_SCALE", "").strip():
        return detect_display_dpi_scale()
    detected = detect_display_dpi_scale() if auto_hidpi else 1.0
    return max(0.75, min(3.0, round(base_ui * detected, 3)))
