"""Tkinter-specific HiDPI scaling and named Tk font resizing."""

from __future__ import annotations

import tkinter as tk
import tkinter.font as tkfont

from ..config.hidpi import resolve_effective_scale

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
