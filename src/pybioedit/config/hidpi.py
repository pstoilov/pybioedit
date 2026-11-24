"""HiDPI scaling detection and Tk font/canvas scaling for Linux/Wayland and desktop displays."""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tkinter as tk
import tkinter.font as tkfont

_BASELINE_FONT_SIZES: dict[str, int] = {}
_NAMED_FONTS: tuple[str, ...] = (
    "TkDefaultFont",
    "TkTextFont",
    "TkMenuFont",
    "TkFixedFont",
    "TkHeadingFont",
    "TkCaptionFont",
    "TkSmallCaptionFont",
    "TkIconFont",
)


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


def apply_hidpi_scaling(
    root: tk.Misc,
    ui_scale: float = 1.0,
    auto_hidpi: bool = True,
) -> float:
    """Apply Tk scaling (`tk scaling`) and scale named Tk fonts idempotently on `root`."""
    scale = resolve_effective_scale(ui_scale=ui_scale, auto_hidpi=auto_hidpi)

    try:
        tk_scaling = (96.0 / 72.0) * scale
        root.tk.call("tk", "scaling", tk_scaling)
    except Exception:
        pass

    try:
        available_names = set(tkfont.names(root=root))
    except Exception:
        available_names = set()

    for fname in _NAMED_FONTS:
        if fname not in available_names:
            continue
        try:
            fobj = tkfont.nametofont(fname, root=root)
            cur_sz = int(fobj.cget("size"))
            is_px = cur_sz < 0
            abs_base = _BASELINE_FONT_SIZES.get(fname)
            if abs_base is None:
                abs_base = max(7, abs(cur_sz) if cur_sz != 0 else 10)
                _BASELINE_FONT_SIZES[fname] = abs_base
            new_abs = max(7, min(32, int(round(abs_base * scale))))
            fobj.configure(size=-new_abs if is_px else new_abs)
        except Exception:
            continue

    return scale
