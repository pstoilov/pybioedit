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
    "edit.select_all": "Select All Sequences",
    "edit.toggle_lock": "Toggle Lock Selected Sequence",
    "edit.toggle_edit_mode": "Toggle Insert / Overwrite Mode",
    "edit.preferences": "Open Preferences",
    "seq.new_sequence": "New Sequence",
    "seq.edit_sequence": "Edit Selected Sequence",
    "seq.six_frame": "Sorted Six Frame Translation",
    "seq.plasmid_map": "Plasmid / Feature Map",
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
    "edit.select_all": "<Control-a>",
    "edit.toggle_lock": "<Control-l>",
    "edit.toggle_edit_mode": "<Insert>",
    "edit.preferences": "<Control-comma>",
    "seq.new_sequence": "<Control-Shift-N>",
    "seq.edit_sequence": "<Control-e>",
    "seq.six_frame": "<Control-t>",
    "seq.plasmid_map": "<Control-m>",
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
