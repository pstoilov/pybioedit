"""Tabler-style icon-only compact toolbar and responsive overflow manager for PyBioEdit."""

from __future__ import annotations

import math
import tkinter as tk
from tkinter import ttk
from typing import Callable

from ..config.hidpi import resolve_effective_scale

# Tabler icon names mapped to concise fallback glyphs/labels for tooltips & accessibility
TABLER_ICON_SPECS: dict[str, tuple[str, str]] = {
    "file-open": ("folder-open", "Open"),
    "device-floppy": ("save", "Save"),
    "file-plus": ("file-plus", "New"),
    "check": ("check", "Apply"),
    "zoom-in": ("zoom-in", "Zoom +"),
    "zoom-out": ("zoom-out", "Zoom -"),
    "maximize": ("maximize", "Size +"),
    "minimize": ("minimize", "Size -"),
    "arrows-horizontal-plus": ("x-zoom-in", "X +"),
    "arrows-horizontal-minus": ("x-zoom-out", "X -"),
    "arrows-vertical-plus": ("gain-up", "Gain +"),
    "arrows-vertical-minus": ("gain-down", "Gain -"),
    "palette": ("palette", "Theme"),
    "dna": ("dna", "Sequence"),
    "scissors": ("cut", "Cut"),
    "copy": ("copy", "Copy"),
    "clipboard": ("paste", "Paste"),
    "arrow-back-up": ("undo", "Undo"),
    "arrow-forward-up": ("redo", "Redo"),
    "trash": ("trash", "Delete"),
    "plus": ("plus", "Add"),
    "edit": ("edit", "Edit"),
    "arrows-exchange": ("revcomp", "RevComp"),
    "cut-trim": ("trim", "Trim"),
    "refresh": ("reset", "Reset"),
    "git-merge": ("contig", "Contig"),
    "microscope": ("variants", "Variants"),
    "list": ("features", "Features"),
    "circle-dot": ("map", "Map"),
    "target": ("primers", "Primers"),
    "download": ("export", "Export"),
    "chevrons-right": ("more", "»"),
}


class _ToolbarTooltip:
    """Lightweight hover tooltip for icon-only toolbar buttons."""

    def __init__(self, widget: tk.Widget, text: str):
        self.widget = widget
        self.text = text
        self._tip: tk.Toplevel | None = None
        widget.bind("<Enter>", self._show, add="+")
        widget.bind("<Leave>", self._hide, add="+")
        widget.bind("<ButtonPress>", self._hide, add="+")

    def _show(self, _event=None) -> None:
        if self._tip is not None or not self.text:
            return
        try:
            x = self.widget.winfo_rootx() + 4
            y = self.widget.winfo_rooty() + self.widget.winfo_height() + 4
            tip = tk.Toplevel(self.widget)
            tip.wm_overrideredirect(True)
            tip.wm_geometry(f"+{x}+{y}")
            lbl = tk.Label(
                tip,
                text=self.text,
                background="#263238",
                foreground="#ffffff",
                relief=tk.SOLID,
                borderwidth=1,
                padx=6,
                pady=2,
                font=("TkDefaultFont", 8),
            )
            lbl.pack()
            self._tip = tip
        except tk.TclError:
            self._tip = None

    def _hide(self, _event=None) -> None:
        if self._tip is not None:
            try:
                self._tip.destroy()
            except tk.TclError:
                pass
            self._tip = None


def build_tabler_photoimage(
    root: tk.Misc,
    icon_name: str,
    size_px: int = 18,
    fg_hex: str = "#263238",
) -> tk.PhotoImage | None:
    """Create a crisp Tk PhotoImage using function-matched Tabler-style stroke geometry."""
    try:
        sz = max(14, min(48, int(size_px)))
        img = tk.PhotoImage(master=root, width=sz, height=sz)
    except Exception:
        return None

    def _put_px(x: int, y: int, col: str = fg_hex) -> None:
        if 0 <= x < sz and 0 <= y < sz:
            try:
                img.put(col, to=(x, y))
            except Exception:
                pass

    def _line(x0: float, y0: float, x1: float, y1: float, col: str = fg_hex, thick: bool = True) -> None:
        steps = max(int(max(abs(x1 - x0), abs(y1 - y0)) * 2.5), 1)
        for i in range(steps + 1):
            t = i / steps
            px = int(round(x0 + (x1 - x0) * t))
            py = int(round(y0 + (y1 - y0) * t))
            _put_px(px, py, col)
            if thick:
                _put_px(px + 1, py, col)

    def _rect(x0: float, y0: float, x1: float, y1: float, col: str = fg_hex) -> None:
        _line(x0, y0, x1, y0, col)
        _line(x1, y0, x1, y1, col)
        _line(x1, y1, x0, y1, col)
        _line(x0, y1, x0, y0, col)

    def _circle(cx_c: float, cy_c: float, r: float, col: str = fg_hex, start_deg: int = 0, end_deg: int = 360) -> None:
        for deg in range(start_deg, end_deg + 1, 8):
            rad = math.radians(deg)
            px = int(round(cx_c + r * math.cos(rad)))
            py = int(round(cy_c + r * math.sin(rad)))
            _put_px(px, py, col)
            _put_px(px + 1, py, col)

    m = sz * 0.16
    u = sz - 2.0 * m
    cx = sz * 0.5
    cy = sz * 0.5
    r_end = sz - m

    if icon_name == "file-plus":
        # Document with folded top-right corner and '+' inside
        fold = u * 0.30
        _line(m + 1, m, r_end - fold, m)
        _line(r_end - fold, m, r_end - 1, m + fold)
        _line(r_end - 1, m + fold, r_end - 1, r_end)
        _line(r_end - 1, r_end, m + 1, r_end)
        _line(m + 1, r_end, m + 1, m)
        _line(cx, cy - 1, cx, cy + u * 0.32)
        _line(cx - u * 0.18, cy + u * 0.14, cx + u * 0.18, cy + u * 0.14)

    elif icon_name == "file-open":
        # Open folder with tab
        tab_w = u * 0.42
        tab_h = u * 0.18
        _line(m, m + tab_h, m, r_end)
        _line(m, m + tab_h, m + tab_w * 0.2, m)
        _line(m + tab_w * 0.2, m, m + tab_w, m)
        _line(m + tab_w, m, m + tab_w + 2, m + tab_h)
        _line(m + tab_w + 2, m + tab_h, r_end, m + tab_h)
        _line(r_end, m + tab_h, r_end, r_end)
        _line(m, r_end, r_end, r_end)
        _line(m + 2, cy + 1, r_end - 2, cy + 1)

    elif icon_name == "device-floppy":
        # Floppy disk: outer bevel, top shutter, bottom label
        _line(m, m, r_end - u * 0.22, m)
        _line(r_end - u * 0.22, m, r_end, m + u * 0.22)
        _line(r_end, m + u * 0.22, r_end, r_end)
        _line(r_end, r_end, m, r_end)
        _line(m, r_end, m, m)
        _rect(m + u * 0.22, m, r_end - u * 0.28, m + u * 0.32)
        _rect(m + u * 0.18, cy + u * 0.08, r_end - u * 0.18, r_end)

    elif icon_name == "check":
        _line(m + 1, cy + 1, cx - 1, r_end - 2)
        _line(cx - 1, r_end - 2, r_end, m + 2)

    elif icon_name == "copy":
        # Two overlapping sheets
        off = u * 0.24
        _rect(m + off, m, r_end, r_end - off)
        _line(m, m + off, m, r_end)
        _line(m, r_end, r_end - off, r_end)
        _line(m, m + off, m + off, m + off)

    elif icon_name == "clipboard":
        # Clipboard with top clip
        _rect(m + 1, m + u * 0.16, r_end - 1, r_end)
        _rect(cx - u * 0.22, m, cx + u * 0.22, m + u * 0.24)
        _line(m + 4, cy + 1, r_end - 4, cy + 1)
        _line(m + 4, cy + 4, r_end - 4, cy + 4)

    elif icon_name == "scissors":
        # Two handle rings + crossed blades
        _circle(m + u * 0.22, r_end - u * 0.22, u * 0.16)
        _circle(m + u * 0.22, m + u * 0.22, u * 0.16)
        _line(m + u * 0.34, m + u * 0.28, r_end, r_end - u * 0.16)
        _line(m + u * 0.34, r_end - u * 0.28, r_end, m + u * 0.16)

    elif icon_name == "arrow-back-up":
        # Undo: left-pointing curved arrow
        _line(m + 1, cy - 1, m + u * 0.34, m + 1)
        _line(m + 1, cy - 1, m + u * 0.34, cy + u * 0.22)
        _line(m + 1, cy - 1, r_end - u * 0.22, cy - 1)
        _line(r_end - u * 0.22, cy - 1, r_end, cy + u * 0.14)
        _line(r_end, cy + u * 0.14, r_end, r_end - u * 0.16)
        _line(r_end, r_end - u * 0.16, cx, r_end - u * 0.16)

    elif icon_name == "arrow-forward-up":
        # Redo: right-pointing curved arrow
        _line(r_end - 1, cy - 1, r_end - u * 0.34, m + 1)
        _line(r_end - 1, cy - 1, r_end - u * 0.34, cy + u * 0.22)
        _line(r_end - 1, cy - 1, m + u * 0.22, cy - 1)
        _line(m + u * 0.22, cy - 1, m, cy + u * 0.14)
        _line(m, cy + u * 0.14, m, r_end - u * 0.16)
        _line(m, r_end - u * 0.16, cx, r_end - u * 0.16)

    elif icon_name in ("zoom-in", "zoom-out"):
        r = u * 0.34
        ocx, ocy = m + r + 1.0, m + r + 1.0
        _circle(ocx, ocy, r)
        _line(ocx + r * 0.72, ocy + r * 0.72, r_end, r_end)
        _line(ocx - r * 0.48, ocy, ocx + r * 0.48, ocy)
        if icon_name == "zoom-in":
            _line(ocx, ocy - r * 0.48, ocx, ocy + r * 0.48)

    elif icon_name in ("maximize", "minimize"):
        # Size + / Size - (expand / shrink frame)
        if icon_name == "maximize":
            _line(m, m, m + u * 0.32, m)
            _line(m, m, m, m + u * 0.32)
            _line(r_end, r_end, r_end - u * 0.32, r_end)
            _line(r_end, r_end, r_end, r_end - u * 0.32)
            _line(m, m, cx - 1, cy - 1)
            _line(r_end, r_end, cx + 1, cy + 1)
        else:
            _line(cx - 1, cy - 1, m, m)
            _line(cx + 1, cy + 1, r_end, r_end)
            _rect(cx - u * 0.22, cy - u * 0.22, cx + u * 0.22, cy + u * 0.22)

    elif icon_name in ("arrows-horizontal-plus", "arrows-horizontal-minus"):
        _line(m, cy, r_end, cy)
        _line(m, cy, m + 3, cy - 3)
        _line(m, cy, m + 3, cy + 3)
        _line(r_end, cy, r_end - 3, cy - 3)
        _line(r_end, cy, r_end - 3, cy + 3)
        _line(cx - 2, m + 2, cx + 2, m + 2)
        if icon_name == "arrows-horizontal-plus":
            _line(cx, m, cx, m + 4)

    elif icon_name in ("arrows-vertical-plus", "arrows-vertical-minus"):
        _line(cx - 3, r_end, cx - 3, m)
        _line(cx - 3, m, cx - 6, m + 3)
        _line(cx - 3, m, cx, m + 3)
        _line(cx + 2, cy, r_end, cy)
        if icon_name == "arrows-vertical-plus":
            _line(cx + 5, cy - 3, cx + 5, cy + 3)

    elif icon_name == "git-merge":
        # Contig assembly: two nodes merging into one
        _circle(m + u * 0.20, m + u * 0.20, u * 0.14)
        _circle(m + u * 0.20, r_end - u * 0.20, u * 0.14)
        _circle(r_end - u * 0.20, cy, u * 0.14)
        _line(m + u * 0.20, m + u * 0.34, m + u * 0.20, r_end - u * 0.34)
        _line(m + u * 0.32, m + u * 0.26, r_end - u * 0.34, cy)

    elif icon_name == "dna":
        # Double helix crossover
        _line(m + 2, m, r_end - 2, r_end)
        _line(r_end - 2, m, m + 2, r_end)
        _line(m + 3, m + u * 0.22, r_end - 3, m + u * 0.22)
        _line(m + 3, r_end - u * 0.22, r_end - 3, r_end - u * 0.22)

    elif icon_name == "plus":
        _line(cx, m + 1, cx, r_end - 1)
        _line(m + 1, cy, r_end - 1, cy)

    elif icon_name == "edit":
        # Diagonal pencil
        _line(m + 1, r_end - 1, r_end - 2, m + 2)
        _line(m + 3, r_end, r_end, m + 4)
        _line(m + 1, r_end - 1, m + 1, r_end - 4)

    elif icon_name == "trash":
        _line(m, m + 2, r_end, m + 2)
        _line(cx - 2, m, cx + 2, m)
        _rect(m + 2, m + 2, r_end - 2, r_end)
        _line(cx - 2, m + 5, cx - 2, r_end - 2)
        _line(cx + 2, m + 5, cx + 2, r_end - 2)

    elif icon_name == "arrows-exchange":
        # Opposing arrows (RevComp)
        _line(m, cy - 3, r_end, cy - 3)
        _line(r_end, cy - 3, r_end - 3, cy - 6)
        _line(r_end, cy - 3, r_end - 3, cy)
        _line(m, cy + 3, r_end, cy + 3)
        _line(m, cy + 3, m + 3, cy)
        _line(m, cy + 3, m + 3, cy + 6)

    elif icon_name == "cut-trim":
        # Trim: vertical cut line + inward bracket
        _line(cx, m, cx, r_end)
        _line(m, cy, cx - 2, cy)
        _line(cx - 2, cy, cx - 5, cy - 3)
        _line(cx - 2, cy, cx - 5, cy + 3)
        _line(r_end, cy, cx + 2, cy)
        _line(cx + 2, cy, cx + 5, cy - 3)
        _line(cx + 2, cy, cx + 5, cy + 3)

    elif icon_name == "refresh":
        _circle(cx, cy, u * 0.38, start_deg=35, end_deg=325)
        _line(r_end - 2, m + 2, r_end - 2, m + 6)
        _line(r_end - 2, m + 6, r_end - 6, m + 6)

    elif icon_name == "microscope":
        # Variant caller / microscope lens
        _circle(cx, cy - 2, u * 0.24)
        _line(cx, cy + 2, cx, r_end - 2)
        _line(m + 2, r_end - 1, r_end - 2, r_end - 1)
        _line(cx + 3, cy - 4, r_end - 1, m + 1)

    elif icon_name == "list":
        # Features list: 3 horizontal rows
        for dy in (-u * 0.30, 0.0, u * 0.30):
            _put_px(int(round(m + 1)), int(round(cy + dy)))
            _put_px(int(round(m + 2)), int(round(cy + dy)))
            _line(m + 5, cy + dy, r_end, cy + dy)

    elif icon_name == "circle-dot":
        # Plasmid map: circle + center dot
        _circle(cx, cy, u * 0.42)
        _circle(cx, cy, u * 0.12)

    elif icon_name == "target":
        # Primers: concentric target + crosshair
        _circle(cx, cy, u * 0.40)
        _line(cx, m, cx, m + 3)
        _line(cx, r_end - 3, cx, r_end)
        _line(m, cy, m + 3, cy)
        _line(r_end - 3, cy, r_end, cy)

    elif icon_name == "download":
        # Export: downward arrow into tray
        _line(cx, m, cx, r_end - 4)
        _line(cx, r_end - 4, cx - 4, r_end - 8)
        _line(cx, r_end - 4, cx + 4, r_end - 8)
        _line(m, r_end - 3, m, r_end)
        _line(m, r_end, r_end, r_end)
        _line(r_end, r_end - 3, r_end, r_end)

    elif icon_name == "chevrons-right":
        _line(m + 1, m + 2, cx, cy)
        _line(cx, cy, m + 1, r_end - 2)
        _line(cx, m + 2, r_end - 1, cy)
        _line(r_end - 1, cy, cx, r_end - 2)

    else:
        _rect(m, m, r_end, r_end)
        _line(m + 3, cy, r_end - 3, cy)

    return img


class CompactToolbarManager:
    """Responsive icon-only toolbar with full `»` spillover for buttons, radio groups, comboboxes, and checkbuttons."""

    def __init__(self, parent: tk.Misc, ui_scale: float = 1.0, auto_hidpi: bool = True):
        self.parent = parent
        scale = resolve_effective_scale(ui_scale=ui_scale, auto_hidpi=auto_hidpi)
        self.icon_px = max(16, min(32, int(round(18 * scale))))
        self._images: list[tk.PhotoImage] = []
        self._tooltips: list[_ToolbarTooltip] = []
        self._submenus: list[tk.Menu] = []

        self.frame = ttk.Frame(parent, padding=(4, 2))
        self.frame.pack(side=tk.TOP, fill=tk.X)

        self._left_bar = ttk.Frame(self.frame)
        self._left_bar.pack(side=tk.LEFT, fill=tk.X, expand=True)

        self._right_bar = ttk.Frame(self.frame)
        self._right_bar.pack(side=tk.RIGHT)

        self._more_btn = ttk.Menubutton(self._right_bar, text="»", width=3)
        self._more_menu = tk.Menu(self._more_btn, tearoff=0)
        self._more_btn.configure(menu=self._more_menu)
        self._more_btn.pack(side=tk.RIGHT, padx=(2, 0))

        # Each entry: dict with keys: kind, widget, label, min_width_px, ...
        self._entries: list[dict] = []
        self.overflow_items: list[str] = []
        self.frame.bind("<Configure>", lambda _e: self._reflow())

    def add_action(
        self,
        label: str,
        command: Callable[[], None],
        tabler_icon: str | None = None,
        min_width_px: int = 30,
        icon_only: bool = True,
        tooltip: str | None = None,
    ) -> ttk.Button:
        img = (
            build_tabler_photoimage(self.parent, tabler_icon, size_px=self.icon_px)
            if tabler_icon
            else None
        )
        if img is not None:
            self._images.append(img)
            if icon_only:
                btn = ttk.Button(
                    self._left_bar,
                    image=img,
                    command=command,
                    padding=(3, 2),
                )
            else:
                btn = ttk.Button(
                    self._left_bar,
                    text=f" {label}",
                    image=img,
                    compound=tk.LEFT,
                    command=command,
                    padding=(4, 2),
                )
        else:
            btn = ttk.Button(self._left_bar, text=label, command=command, padding=(4, 2))

        btn.pack(side=tk.LEFT, padx=1)
        self._tooltips.append(_ToolbarTooltip(btn, tooltip or label))
        self._entries.append(
            {
                "kind": "action",
                "widget": btn,
                "label": label,
                "command": command,
                "min_width_px": max(26, int(min_width_px)) if (img is not None and icon_only) else max(48, int(min_width_px)),
            }
        )
        return btn

    def add_radio_group(
        self,
        group_label: str,
        variable: tk.Variable,
        options: list[tuple[str, str]],
        command: Callable[[], None] | None = None,
        min_width_px: int = 96,
    ) -> ttk.Frame:
        grp = ttk.Frame(self._left_bar)
        for text, val in options:
            rb = ttk.Radiobutton(
                grp,
                text=text,
                variable=variable,
                value=val,
                command=command,
            )
            rb.pack(side=tk.LEFT, padx=(0, 2))
        grp.pack(side=tk.LEFT, padx=(2, 2))
        self._entries.append(
            {
                "kind": "radio_group",
                "widget": grp,
                "label": group_label,
                "variable": variable,
                "options": list(options),
                "command": command,
                "min_width_px": int(min_width_px),
            }
        )
        return grp

    def add_combobox(
        self,
        label: str,
        variable: tk.Variable,
        values: list[str],
        command: Callable[[], None] | None = None,
        width: int = 8,
        show_label: bool = False,
        min_width_px: int = 72,
    ) -> ttk.Combobox:
        wrap = ttk.Frame(self._left_bar)
        if show_label:
            ttk.Label(wrap, text=f"{label}:").pack(side=tk.LEFT, padx=(0, 2))
        cb = ttk.Combobox(
            wrap,
            textvariable=variable,
            values=list(values),
            width=width,
            state="readonly",
        )
        cb.pack(side=tk.LEFT)
        if command is not None:
            cb.bind("<<ComboboxSelected>>", lambda _e: command())
        wrap.pack(side=tk.LEFT, padx=(2, 2))
        self._tooltips.append(_ToolbarTooltip(cb, label))
        self._entries.append(
            {
                "kind": "combobox",
                "widget": wrap,
                "combobox": cb,
                "label": label,
                "variable": variable,
                "values": list(values),
                "command": command,
                "min_width_px": int(min_width_px),
            }
        )
        return cb

    def add_checkbutton(
        self,
        label: str,
        variable: tk.Variable,
        command: Callable[[], None] | None = None,
        short_label: str | None = None,
        min_width_px: int = 44,
    ) -> ttk.Checkbutton:
        cb = ttk.Checkbutton(
            self._left_bar,
            text=short_label if short_label is not None else label,
            variable=variable,
            command=command,
        )
        cb.pack(side=tk.LEFT, padx=1)
        self._tooltips.append(_ToolbarTooltip(cb, label))
        self._entries.append(
            {
                "kind": "checkbutton",
                "widget": cb,
                "label": label,
                "variable": variable,
                "command": command,
                "min_width_px": int(min_width_px),
            }
        )
        return cb

    def add_widget(
        self,
        widget: tk.Widget,
        label: str,
        min_width_px: int = 90,
        overflow_command: Callable[[], None] | None = None,
    ) -> tk.Widget:
        widget.pack(side=tk.LEFT, padx=(2, 2))
        self._entries.append(
            {
                "kind": "widget",
                "widget": widget,
                "label": label,
                "command": overflow_command,
                "min_width_px": int(min_width_px),
            }
        )
        return widget

    def add_separator(self) -> None:
        sep = ttk.Separator(self._left_bar, orient=tk.VERTICAL)
        sep.pack(side=tk.LEFT, fill=tk.Y, padx=3)
        self._entries.append(
            {
                "kind": "separator",
                "widget": sep,
                "label": "",
                "min_width_px": 7,
            }
        )

    def reflow(self, max_width: int | None = None) -> None:
        self._reflow(max_width=max_width)

    def _reflow(self, max_width: int | None = None) -> None:
        if max_width is not None:
            effective_w = max(1, int(max_width))
        else:
            avail_w = self.frame.winfo_width()
            req_w = self.frame.winfo_reqwidth()
            if avail_w <= 1 and req_w <= 1:
                return
            effective_w = avail_w if avail_w > 1 else req_w

        usable_w = max(120, effective_w - 40)
        used = 0
        self._more_menu.delete(0, tk.END)
        for sm in self._submenus:
            try:
                sm.destroy()
            except tk.TclError:
                pass
        self._submenus.clear()

        overflow_labels: list[str] = []

        for entry in self._entries:
            kind = entry["kind"]
            widget = entry["widget"]
            est_w = entry["min_width_px"]
            w_needed = max(est_w, widget.winfo_reqwidth())

            if kind == "separator":
                if not overflow_labels and (used + w_needed <= usable_w):
                    if not widget.winfo_manager():
                        widget.pack(side=tk.LEFT, fill=tk.Y, padx=3)
                    used += w_needed + 2
                else:
                    if widget.winfo_manager():
                        widget.pack_forget()
                continue

            if not overflow_labels and (used + w_needed <= usable_w or used == 0):
                if not widget.winfo_manager():
                    widget.pack(side=tk.LEFT, padx=1)
                used += w_needed + 2
            else:
                if widget.winfo_manager():
                    widget.pack_forget()
                lbl = entry["label"]
                overflow_labels.append(lbl)

                if kind == "action":
                    self._more_menu.add_command(label=lbl, command=entry["command"])
                elif kind == "checkbutton":
                    self._more_menu.add_checkbutton(
                        label=lbl,
                        variable=entry["variable"],
                        command=entry["command"],
                    )
                elif kind == "radio_group":
                    sub = tk.Menu(self._more_menu, tearoff=0)
                    self._submenus.append(sub)
                    for opt_text, opt_val in entry["options"]:
                        sub.add_radiobutton(
                            label=opt_text,
                            variable=entry["variable"],
                            value=opt_val,
                            command=entry["command"],
                        )
                    self._more_menu.add_cascade(label=lbl, menu=sub)
                elif kind == "combobox":
                    sub = tk.Menu(self._more_menu, tearoff=0)
                    self._submenus.append(sub)
                    cb_cmd = entry["command"]
                    cb_var = entry["variable"]
                    for val in entry["values"]:
                        def _pick(v=val, vr=cb_var, fn=cb_cmd) -> None:
                            vr.set(v)
                            if fn is not None:
                                fn()
                        sub.add_radiobutton(
                            label=str(val),
                            variable=cb_var,
                            value=val,
                            command=_pick,
                        )
                    self._more_menu.add_cascade(label=lbl, menu=sub)
                elif kind == "widget" and entry.get("command") is not None:
                    self._more_menu.add_command(label=lbl, command=entry["command"])

        self.overflow_items = overflow_labels
        if overflow_labels:
            if not self._more_btn.winfo_manager():
                self._more_btn.pack(side=tk.RIGHT, padx=(2, 0))
        else:
            if self._more_btn.winfo_manager():
                self._more_btn.pack_forget()
