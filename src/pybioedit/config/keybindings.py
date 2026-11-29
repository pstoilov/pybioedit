"""Dynamic keyboard shortcut definitions, validation, and conflict detection."""

from __future__ import annotations

import re

ACTION_LABELS: dict[str, str] = {
    "file.new_alignment": "New Empty Alignment",
    "file.open": "Open Alignment / Sequence File",
    "file.save": "Save Alignment / Sequence",
    "file.close_window": "Close Current Window",
    "edit.undo": "Undo",
    "edit.redo": "Redo",
    "edit.cut_fragment": "Cut Selected Fragment / Residue",
    "edit.copy_fragment": "Copy Selected Fragment / Residue",
    "edit.paste_fragment": "Paste Fragment / Residue",
    "edit.cut_sequences": "Cut Selected Sequence(s)",
    "edit.copy_sequences": "Copy Selected Sequence(s)",
    "edit.paste_sequences": "Paste Sequence(s)",
    "edit.delete_sequences": "Delete Selected Sequence(s)",
    "edit.find": "Find Motif / Sequence",
    "edit.select_all": "Select All Sequences",
    "edit.toggle_lock": "Toggle Lock Selected Sequence",
    "edit.toggle_edit_mode": "Toggle Insert / Overwrite Mode",
    "edit.preferences": "Open Preferences",
    "seq.new_sequence": "New Sequence",
    "seq.edit_sequence": "Edit Selected Sequence",
    "seq.six_frame": "Sorted Six Frame Translation",
    "seq.plasmid_map": "Plasmid / Feature Map",
    "seq.revcomp_selected": "Reverse Complement (Selected)",
    "seq.reverse_selected": "Reverse (Selected)",
    "seq.toggle_translation": "Toggle Translation (Selected)",
}

DEFAULT_KEYBINDINGS: dict[str, str] = {
    "file.new_alignment": "<Control-n>",
    "file.open": "<Control-o>",
    "file.save": "<Control-s>",
    "file.close_window": "<Control-w>",
    "edit.undo": "<Control-z>",
    "edit.redo": "<Control-y>",
    "edit.cut_fragment": "<Control-x>",
    "edit.copy_fragment": "<Control-c>",
    "edit.paste_fragment": "<Control-v>",
    "edit.cut_sequences": "<Control-Shift-X>",
    "edit.copy_sequences": "<Control-Shift-C>",
    "edit.paste_sequences": "<Control-Shift-V>",
    "edit.delete_sequences": "<Control-Delete>",
    "edit.find": "<Control-f>",
    "edit.select_all": "<Control-a>",
    "edit.toggle_lock": "<Control-l>",
    "edit.toggle_edit_mode": "<Insert>",
    "edit.preferences": "<Control-comma>",
    "seq.new_sequence": "<Control-Shift-N>",
    "seq.edit_sequence": "<Control-e>",
    "seq.six_frame": "<Control-t>",
    "seq.plasmid_map": "<Control-m>",
    "seq.revcomp_selected": "<Control-r>",
    "seq.reverse_selected": "<Control-Shift-R>",
    "seq.toggle_translation": "<Control-g>",
}

_TK_SEQUENCE_RE = re.compile(r"^<[^>]+>$")


def validate_tk_shortcut(seq: str) -> bool:
    """Return True if seq is a valid non-empty Tk event sequence such as '<Control-s>' or '<F5>'."""
    s = seq.strip()
    if not _TK_SEQUENCE_RE.match(s):
        return False
    inner = s[1:-1].strip()
    return bool(inner) and " " not in inner


def format_shortcut_display(tk_seq: str) -> str:
    """Convert '<Control-Shift-X>' into 'Ctrl+Shift+X' for menu accelerator labels."""
    s = tk_seq.strip()
    if s.startswith("<") and s.endswith(">"):
        s = s[1:-1]
    parts = s.split("-")
    pretty: list[str] = []
    for p in parts:
        low = p.lower()
        if low == "control":
            pretty.append("Ctrl")
        elif low == "comma":
            pretty.append(",")
        elif low == "period":
            pretty.append(".")
        elif low == "delete":
            pretty.append("Del")
        else:
            pretty.append(p.upper() if len(p) == 1 else p)
    return "+".join(pretty)


def detect_shortcut_conflicts(bindings: dict[str, str]) -> dict[str, list[str]]:
    """Return mapping of normalized Tk shortcut -> list of action IDs sharing it (when >= 2)."""
    by_seq: dict[str, list[str]] = {}
    for action_id, seq in bindings.items():
        norm = seq.strip()
        if not norm:
            continue
        by_seq.setdefault(norm, []).append(action_id)
    return {seq: acts for seq, acts in by_seq.items() if len(acts) > 1}


def tk_shortcut_to_portable(tk_seq: str) -> str:
    """Convert a Tk shortcut like '<Control-Shift-X>' into a Qt/portable chord 'Ctrl+Shift+X'."""
    s = tk_seq.strip()
    if s.startswith("<") and s.endswith(">"):
        s = s[1:-1]
    parts = [p for p in s.split("-") if p]
    out: list[str] = []
    for p in parts:
        low = p.lower()
        if low == "control":
            out.append("Ctrl")
        elif low == "shift":
            out.append("Shift")
        elif low == "alt":
            out.append("Alt")
        elif low in ("command", "meta"):
            out.append("Meta")
        elif low == "comma":
            out.append(",")
        elif low == "period":
            out.append(".")
        elif low == "delete":
            out.append("Del")
        elif low == "insert":
            out.append("Ins")
        else:
            out.append(p.upper() if len(p) == 1 else p)
    return "+".join(out)


def portable_to_tk_shortcut(portable: str) -> str:
    """Convert a portable/Qt chord like 'Ctrl+Shift+X' into a Tk event sequence '<Control-Shift-X>'."""
    s = portable.strip()
    if not s:
        return ""
    if s.startswith("<") and s.endswith(">"):
        return s
    parts = [p.strip() for p in s.split("+") if p.strip()]
    has_shift = any(p.lower() == "shift" for p in parts)
    tk_parts: list[str] = []
    for p in parts:
        low = p.lower()
        if low in ("ctrl", "control"):
            tk_parts.append("Control")
        elif low == "shift":
            tk_parts.append("Shift")
        elif low == "alt":
            tk_parts.append("Alt")
        elif low in ("meta", "cmd", "command"):
            tk_parts.append("Meta")
        elif p == ",":
            tk_parts.append("comma")
        elif p == ".":
            tk_parts.append("period")
        elif low in ("del", "delete"):
            tk_parts.append("Delete")
        elif low in ("ins", "insert"):
            tk_parts.append("Insert")
        elif len(p) == 1 and p.isalpha():
            tk_parts.append(p.upper() if has_shift else p.lower())
        else:
            tk_parts.append(p)
    return f"<{'-'.join(tk_parts)}>"
