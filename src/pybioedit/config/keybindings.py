"""Dynamic keyboard shortcut definitions, validation, and conflict detection."""

from __future__ import annotations

import re

ACTION_GROUPS: list[tuple[str, list[str]]] = [
    (
        "File",
        [
            "file.new_alignment",
            "file.open",
            "file.import_sequences",
            "tool.trace",
            "file.save",
            "file.save_as",
            "file.export_svg",
            "file.export_graphic",
            "file.export_alignment_graphic",
            "file.close_window",
        ],
    ),
    (
        "Edit",
        [
            "edit.undo",
            "edit.redo",
            "edit.cut_fragment",
            "edit.copy_fragment",
            "edit.paste_fragment",
            "edit.cut_sequences",
            "edit.copy_sequences",
            "edit.paste_sequences",
            "edit.find",
            "edit.select_all",
            "edit.select_to_beginning",
            "edit.select_to_end",
            "edit.insert_gap",
            "edit.degap_sequences",
            "edit.strip_all_gap_columns",
            "edit.pad_all_sequences",
            "edit.toggle_lock",
            "edit.rename_sequence",
            "edit.delete_sequences",
            "edit.toggle_edit_mode",
            "edit.preferences",
        ],
    ),
    (
        "Sequence",
        [
            "seq.new_sequence",
            "seq.edit_sequence",
            "seq.plasmid_map",
            "seq.toggle_topology",
            "seq.six_frame",
            "seq.extract_transcripts",
            "seq.extract_exons",
            "seq.set_reference_row",
            "seq.set_consensus_reference",
            "seq.revcomp_selected",
            "seq.revcomp_all",
            "seq.complement_selected",
            "seq.reverse_selected",
            "seq.dna_to_rna",
            "seq.rna_to_dna",
            "seq.toggle_translation",
            "seq.translate_frame1",
            "seq.translate_frame2",
            "seq.translate_frame3",
            "seq.sort_by_name",
            "seq.sort_by_cursor_col",
        ],
    ),
    (
        "Tools",
        [
            "tool.muscle",
            "tool.mafft",
            "tool.entropy_plot",
            "tool.local_blast",
            "tool.primer3",
            "tool.virtual_pcr",
            "tool.recombination",
            "tool.contig",
            "tool.restriction_digest",
            "tool.digest_comparison",
            "tool.viennarna",
        ],
    ),
    (
        "View",
        [
            "view.zoom_in",
            "view.zoom_out",
        ],
    ),
]

ACTION_LABELS: dict[str, str] = {
    # File
    "file.new_alignment": "New Empty Alignment (New Window)",
    "file.open": "Open Alignment / Sequence File...",
    "file.import_sequences": "Import Sequences into Current Window...",
    "tool.trace": "Open Sanger Trace (.ab1/.scf)...",
    "file.save": "Save Alignment / Sequence",
    "file.save_as": "Save As...",
    "file.export_svg": "Export Publication SVG...",
    "file.export_graphic": "Export Sequence Graphic (SVG/PDF/PNG)...",
    "file.export_alignment_graphic": "Export Alignment Graphic (SVG/PDF/PNG)...",
    "file.close_window": "Close Current Window",
    # Edit
    "edit.undo": "Undo",
    "edit.redo": "Redo",
    "edit.cut_fragment": "Cut Selected Fragment / Residue",
    "edit.copy_fragment": "Copy Selected Fragment / Residue",
    "edit.paste_fragment": "Paste Fragment / Residue",
    "edit.cut_sequences": "Cut Selected Sequence(s)",
    "edit.copy_sequences": "Copy Selected Sequence(s)",
    "edit.paste_sequences": "Paste Sequence(s)",
    "edit.find": "Find Motif / Sequence...",
    "edit.select_all": "Select All Sequences",
    "edit.select_to_beginning": "Select to Beginning",
    "edit.select_to_end": "Select to End",
    "edit.insert_gap": "Insert Gap at Cursor",
    "edit.degap_sequences": "Degap Selected Sequence(s)",
    "edit.strip_all_gap_columns": "Strip All-Gap Columns",
    "edit.pad_all_sequences": "Pad All Sequences to Equal Length",
    "edit.toggle_lock": "Toggle Lock Selected Sequence",
    "edit.rename_sequence": "Rename Selected Sequence...",
    "edit.delete_sequences": "Delete Selected Sequence(s)",
    "edit.toggle_edit_mode": "Toggle Insert / Overwrite Mode",
    "edit.preferences": "Open Preferences...",
    # Sequence
    "seq.new_sequence": "New Sequence...",
    "seq.edit_sequence": "Edit Selected Sequence...",
    "seq.plasmid_map": "Plasmid / Feature Map...",
    "seq.toggle_topology": "Toggle Linear / Circular Topology",
    "seq.six_frame": "Sorted Six Frame Translation...",
    "seq.extract_transcripts": "Extract Spliced Transcripts...",
    "seq.extract_exons": "Extract Exons from Transcripts...",
    "seq.set_reference_row": "Set Selected as Reference Row",
    "seq.set_consensus_reference": "Set Consensus as Reference Row",
    "seq.revcomp_selected": "Reverse Complement (Selected)",
    "seq.revcomp_all": "Reverse Complement (All)",
    "seq.complement_selected": "Complement (Selected)",
    "seq.reverse_selected": "Reverse (Selected)",
    "seq.dna_to_rna": "DNA -> RNA (T to U)",
    "seq.rna_to_dna": "RNA -> DNA (U to T)",
    "seq.toggle_translation": "Toggle Translation (Selected)",
    "seq.translate_frame1": "Translate Alignment (Frame 1)",
    "seq.translate_frame2": "Translate Alignment (Frame 2)",
    "seq.translate_frame3": "Translate Alignment (Frame 3)",
    "seq.sort_by_name": "Sort by Sequence Name",
    "seq.sort_by_cursor_col": "Sort by Residue at Cursor Column",
    # Tools
    "tool.muscle": "Align with MUSCLE v5...",
    "tool.mafft": "Align with MAFFT (User-Installed)...",
    "tool.entropy_plot": "Positional Entropy (Hx) Plot...",
    "tool.local_blast": "Local BLAST+ Search (User-Installed)...",
    "tool.primer3": "Design PCR Primers (Primer3)...",
    "tool.virtual_pcr": "Virtual PCR & Gel Simulation...",
    "tool.recombination": "Site-Specific Recombination (Cre / Flp / Dre / VCre)...",
    "tool.contig": "Contig Assembly (OLC)...",
    "tool.restriction_digest": "Restriction Digest & Gel Simulation...",
    "tool.digest_comparison": "Compare Sequences by Restriction Digest...",
    "tool.viennarna": "RNA Secondary Structure (ViennaRNA)...",
    # View
    "view.zoom_in": "Zoom In",
    "view.zoom_out": "Zoom Out",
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
    "edit.select_to_beginning": "<Control-Home>",
    "edit.select_to_end": "<Control-End>",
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
