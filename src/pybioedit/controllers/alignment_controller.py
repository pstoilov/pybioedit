"""Toolkit-agnostic AlignmentController managing sequence records, undo/redo, selection, and editing."""

from __future__ import annotations

from ..io.alignment_io import format_fasta, parse_sequences
from ..models import SequenceRecord


class AlignmentController:
    """Headless state & editing controller for a multi-sequence alignment document."""

    def __init__(
        self,
        records: list[SequenceRecord] | None = None,
        max_history: int = 40,
    ):
        self.records: list[SequenceRecord] = [r.clone() for r in records] if records else []
        self.max_history: int = max(5, int(max_history))
        self.undo_stack: list[list[SequenceRecord]] = []
        self.redo_stack: list[list[SequenceRecord]] = []

        self.cursor_row: int = 0
        self.cursor_col: int = 0
        self.selected_rows: set[int] = {0} if self.records else set()
        self.block_selection: tuple[int, int, int, int] | None = None
        self.block_drag_anchor: tuple[int, int] | None = None
        self.reference_row: int | None = None
        self.is_dirty: bool = False

    @property
    def max_cols(self) -> int:
        return max((len(r) for r in self.records), default=0)

    def push_undo(self) -> None:
        snapshot = [r.clone() for r in self.records]
        self.undo_stack.append(snapshot)
        if len(self.undo_stack) > self.max_history:
            self.undo_stack.pop(0)
        self.redo_stack.clear()
        self.is_dirty = True

    def _apply_snapshot(self, snapshot: list[SequenceRecord]) -> None:
        self.records = [r.clone() for r in snapshot]
        self.selected_rows = {
            r for r in self.selected_rows if 0 <= r < len(self.records)
        }
        if self.reference_row is not None and not (0 <= self.reference_row < len(self.records)):
            self.reference_row = None
        self.cursor_row = max(0, min(self.cursor_row, len(self.records) - 1)) if self.records else 0
        self.block_selection = None
        self.block_drag_anchor = None

    def undo(self) -> bool:
        if not self.undo_stack:
            return False
        self.redo_stack.append([r.clone() for r in self.records])
        if len(self.redo_stack) > self.max_history:
            self.redo_stack.pop(0)
        self._apply_snapshot(self.undo_stack.pop())
        self.is_dirty = True
        return True

    def redo(self) -> bool:
        if not self.redo_stack:
            return False
        self.undo_stack.append([r.clone() for r in self.records])
        if len(self.undo_stack) > self.max_history:
            self.undo_stack.pop(0)
        self._apply_snapshot(self.redo_stack.pop())
        self.is_dirty = True
        return True

    def mark_clean(self) -> None:
        self.is_dirty = False

    def mark_dirty(self) -> None:
        self.is_dirty = True

    def select_all_sequences(self) -> None:
        if self.records:
            self.selected_rows = set(range(len(self.records)))

    def normalized_block_selection(self) -> tuple[int, int, int, int] | None:
        if self.block_selection is None or not self.records:
            return None
        r0, r1, c0, c1 = self.block_selection
        lo_r = max(0, min(r0, r1, len(self.records) - 1))
        hi_r = max(0, min(max(r0, r1), len(self.records) - 1))
        lo_c = max(0, min(c0, c1))
        hi_c = max(0, max(c0, c1))
        return (lo_r, hi_r, lo_c, hi_c)

    def extend_block_selection(self, d_row: int, d_col: int) -> tuple[int, int, int, int] | None:
        if not self.records or not (0 <= self.cursor_row < len(self.records)):
            return None
        max_r = len(self.records) - 1
        max_c = max(0, self.max_cols - 1)
        if self.block_drag_anchor is None or self.block_selection is None:
            anchor_r = max(0, min(max_r, self.cursor_row))
            anchor_c = max(0, min(max_c, self.cursor_col))
            self.block_drag_anchor = (anchor_r, anchor_c)
        else:
            anchor_r, anchor_c = self.block_drag_anchor

        new_r = max(0, min(max_r, self.cursor_row + d_row))
        new_c = max(0, min(max_c, self.cursor_col + d_col))
        self.cursor_row = new_r
        self.cursor_col = new_c
        if new_c < anchor_c:
            # Right-to-left selection excludes the base to the right of the anchor cursor
            c0, c1 = new_c, anchor_c - 1
        elif new_c > anchor_c:
            c0, c1 = anchor_c, new_c
        else:
            if new_r == anchor_r and d_col != 0:
                self.block_selection = None
                return None
            c0, c1 = anchor_c, anchor_c
        self.block_selection = (
            min(anchor_r, new_r),
            max(anchor_r, new_r),
            c0,
            c1,
        )
        return self.block_selection

    def toggle_lock(self, rows: list[int] | None = None) -> int:
        targets = (
            list(rows)
            if rows is not None
            else (sorted(self.selected_rows) if self.selected_rows else ([self.cursor_row] if self.records else []))
        )
        toggled = 0
        for r in targets:
            if 0 <= r < len(self.records):
                self.records[r].locked = not self.records[r].locked
                toggled += 1
        return toggled

    def insert_char(self, ch: str, overwrite: bool = False) -> bool:
        if not self.records or not ch:
            return False
        blk = self.normalized_block_selection()
        if blk is not None:
            r0, r1, c0, c1 = blk
            rows = [r for r in range(r0, r1 + 1) if not self.records[r].locked]
            if not rows:
                return False
            self.push_undo()
            for r in rows:
                rec = self.records[r]
                if overwrite:
                    while len(rec.seq) <= c1:
                        rec.seq.append("-")
                    for c in range(c0, c1 + 1):
                        rec.seq[c] = ch
                else:
                    while len(rec.seq) < c0:
                        rec.seq.append("-")
                    rec.seq.insert(c0, ch)
            if not overwrite:
                self.block_selection = (r0, r1, c0 + 1, c1 + 1)
                self.cursor_col = c0 + 1
            else:
                self.cursor_col = c1 + 1
            return True

        target_rows = (
            sorted(r for r in self.selected_rows if 0 <= r < len(self.records) and not self.records[r].locked)
            if len(self.selected_rows) > 1
            else (
                [self.cursor_row]
                if (0 <= self.cursor_row < len(self.records) and not self.records[self.cursor_row].locked)
                else []
            )
        )
        if not target_rows:
            return False
        self.push_undo()
        col = max(0, self.cursor_col)
        for r in target_rows:
            rec = self.records[r]
            while len(rec.seq) < col:
                rec.seq.append("-")
            if overwrite and col < len(rec.seq):
                rec.seq[col] = ch
            else:
                rec.seq.insert(col, ch)
        self.cursor_col = col + 1
        return True

    def delete_char(self, backspace: bool = False) -> bool:
        if not self.records:
            return False
        blk = self.normalized_block_selection()
        if blk is not None:
            r0, r1, c0, c1 = blk
            rows = [r for r in range(r0, r1 + 1) if not self.records[r].locked]
            if not rows:
                return False
            self.push_undo()
            changed = False
            for r in rows:
                rec = self.records[r]
                if c0 < len(rec.seq):
                    del rec.seq[c0 : c1 + 1]
                    changed = True
            if not changed:
                self.undo_stack.pop()
                return False
            self.block_selection = None
            self.block_drag_anchor = None
            self.cursor_col = c0
            return True

        target_rows = (
            sorted(r for r in self.selected_rows if 0 <= r < len(self.records) and not self.records[r].locked)
            if len(self.selected_rows) > 1
            else (
                [self.cursor_row]
                if (0 <= self.cursor_row < len(self.records) and not self.records[self.cursor_row].locked)
                else []
            )
        )
        if not target_rows:
            return False
        target_col = self.cursor_col - 1 if backspace else self.cursor_col
        if target_col < 0:
            return False
        if not any(target_col < len(self.records[r].seq) for r in target_rows):
            return False
        self.push_undo()
        for r in target_rows:
            rec = self.records[r]
            if target_col < len(rec.seq):
                rec.seq.pop(target_col)
        if backspace:
            self.cursor_col = max(0, self.cursor_col - 1)
        return True

    def slide_row(self, row: int, col: int, delta: int) -> bool:
        """Slide sequence residues at `row` from `col` by `delta` (+1 inserts gap, -1 removes gap)."""
        if not (0 <= row < len(self.records)) or delta == 0:
            return False
        rec = self.records[row]
        if rec.locked:
            return False
        pos = max(0, min(col, len(rec.seq)))
        if delta > 0:
            self.push_undo()
            for _ in range(delta):
                rec.seq.insert(pos, "-")
            return True
        # delta < 0: remove up to abs(delta) gaps at or immediately before pos
        removed = 0
        self.push_undo()
        for _ in range(abs(delta)):
            if pos < len(rec.seq) and rec.seq[pos] == "-":
                rec.seq.pop(pos)
                removed += 1
            elif pos > 0 and rec.seq[pos - 1] == "-":
                rec.seq.pop(pos - 1)
                pos -= 1
                removed += 1
            else:
                break
        if removed == 0:
            self.undo_stack.pop()
            return False
        return True

    def extract_fragment_text(self) -> str:
        if not self.records or not (0 <= self.cursor_row < len(self.records)):
            return ""
        blk = self.normalized_block_selection()
        if blk is not None:
            r0, r1, c0, c1 = blk
            lines = ["".join(self.records[r].seq[c0 : c1 + 1]) for r in range(r0, r1 + 1)]
            return "\n".join(lines)
        rec = self.records[self.cursor_row]
        if 0 <= self.cursor_col < len(rec.seq):
            return rec.seq[self.cursor_col]
        return ""

    def cut_fragment_text(self) -> str:
        if not self.records or not (0 <= self.cursor_row < len(self.records)):
            return ""
        text = self.extract_fragment_text()
        if not text:
            return ""
        blk = self.normalized_block_selection()
        self.push_undo()
        changed = False
        if blk is not None:
            r0, r1, c0, c1 = blk
            for r in range(r0, r1 + 1):
                rec = self.records[r]
                if not rec.locked and c0 < len(rec.seq):
                    del rec.seq[c0 : c1 + 1]
                    changed = True
            self.block_selection = None
            self.cursor_col = c0
        else:
            rec = self.records[self.cursor_row]
            if not rec.locked and 0 <= self.cursor_col < len(rec.seq):
                rec.seq.pop(self.cursor_col)
                changed = True
        if not changed:
            self.undo_stack.pop()
            return ""
        return text

    def paste_fragment_text(self, raw_text: str, overwrite: bool = False) -> bool:
        if not raw_text or not self.records or not (0 <= self.cursor_row < len(self.records)):
            return False
        lines = [ln.strip() for ln in raw_text.splitlines() if ln.strip() and not ln.startswith(">")]
        if not lines:
            return False
        self.push_undo()
        changed = False
        for offset, chunk in enumerate(lines):
            r = self.cursor_row + offset
            if r >= len(self.records):
                break
            rec = self.records[r]
            if rec.locked:
                continue
            col = max(0, self.cursor_col)
            while len(rec.seq) < col:
                rec.seq.append("-")
            if overwrite:
                end_col = col + len(chunk)
                if end_col > len(rec.seq):
                    rec.seq.extend(["-"] * (end_col - len(rec.seq)))
                rec.seq[col:end_col] = list(chunk)
            else:
                rec.seq[col:col] = list(chunk)
            changed = True
        if not changed:
            self.undo_stack.pop()
            return False
        self.cursor_col += len(lines[0])
        return True

    def copy_selected_fasta(self) -> str:
        targets = sorted(self.selected_rows) if self.selected_rows else (
            [self.cursor_row] if self.records else []
        )
        recs = [self.records[i] for i in targets if 0 <= i < len(self.records)]
        return format_fasta(recs) if recs else ""

    def degap_selected_sequences(self) -> tuple[int, int]:
        """Remove all gap characters ('-', '.') from selected unlocked sequences.

        Returns `(modified_sequence_count, removed_gap_count)`.
        """
        rows = sorted(self.selected_rows)
        if not rows and 0 <= self.cursor_row < len(self.records):
            rows = [self.cursor_row]
        if not rows:
            return (0, 0)

        targets: list[tuple[int, list[str], int]] = []
        total_removed = 0
        for row in rows:
            if not (0 <= row < len(self.records)):
                continue
            rec = self.records[row]
            if rec.locked:
                continue
            degapped = [ch for ch in rec.seq if ch not in ("-", ".")]
            removed = len(rec.seq) - len(degapped)
            if removed > 0:
                targets.append((row, degapped, removed))
                total_removed += removed

        if not targets:
            return (0, 0)

        self.push_undo()
        for row, degapped, _removed in targets:
            self.records[row].seq = degapped
        self.block_selection = None
        self.block_drag_anchor = None
        if 0 <= self.cursor_row < len(self.records):
            self.cursor_col = min(self.cursor_col, len(self.records[self.cursor_row].seq))
        return (len(targets), total_removed)

    def delete_selected_sequences(self) -> int:
        targets = sorted(self.selected_rows) if self.selected_rows else (
            [self.cursor_row] if self.records else []
        )
        removable = [i for i in targets if 0 <= i < len(self.records) and not self.records[i].locked]
        if not removable:
            return 0
        self.push_undo()
        for idx in reversed(removable):
            self.records.pop(idx)
        self.selected_rows = {0} if self.records else set()
        self.cursor_row = min(self.cursor_row, len(self.records) - 1) if self.records else 0
        self.block_selection = None
        return len(removable)

    def paste_fasta_records(self, fasta_text: str) -> int:
        if not fasta_text or not fasta_text.strip():
            return 0
        parsed = parse_sequences(fasta_text)
        if not parsed:
            return 0
        self.push_undo()
        insert_at = min(len(self.records), self.cursor_row + 1) if self.records else 0
        for offset, rec in enumerate(parsed):
            self.records.insert(insert_at + offset, rec)
        self.selected_rows = set(range(insert_at, insert_at + len(parsed)))
        return len(parsed)

    def reorder_sequence(self, src_row: int, dst_row: int) -> bool:
        if not (0 <= src_row < len(self.records)) or not (0 <= dst_row < len(self.records)):
            return False
        if src_row == dst_row:
            return False
        self.push_undo()
        rec = self.records.pop(src_row)
        self.records.insert(dst_row, rec)
        self.cursor_row = dst_row
        self.selected_rows = {dst_row}
        return True

    def find_motif(
        self,
        motif: str,
        start_row: int | None = None,
        start_col: int | None = None,
    ) -> tuple[int, int, int] | None:
        """Search for `motif` (case-insensitive, gap-tolerant) across alignment rows.

        Starts after `(start_row, start_col)` and wraps around. Returns
        `(row_idx, col_start, col_end)` in 0-based inclusive alignment coordinates.
        """
        q = "".join(ch for ch in (motif or "").upper() if not ch.isspace() and ch not in ("-", "."))
        if not q or not self.records:
            return None

        n_rows = len(self.records)
        r0 = self.cursor_row if start_row is None else max(0, min(n_rows - 1, int(start_row)))
        c0 = (self.cursor_col + 1) if start_col is None else max(0, int(start_col))

        row_order = list(range(r0, n_rows)) + list(range(0, r0 + 1))
        for step_idx, r_idx in enumerate(row_order):
            seq = self.records[r_idx].seq
            ungapped_chars: list[str] = []
            col_map: list[int] = []
            for col_i, ch in enumerate(seq):
                if ch not in ("-", ".", " "):
                    ungapped_chars.append(ch.upper())
                    col_map.append(col_i)
            ungapped = "".join(ungapped_chars)
            if len(ungapped) < len(q):
                continue

            min_col = c0 if step_idx == 0 else 0
            max_col = c0 - 1 if (step_idx == len(row_order) - 1 and step_idx > 0) else len(seq)
            search_from = 0
            while True:
                hit = ungapped.find(q, search_from)
                if hit < 0:
                    break
                c_start = col_map[hit]
                c_end = col_map[hit + len(q) - 1]
                if c_start >= min_col and c_start <= max_col:
                    self.cursor_row = r_idx
                    self.cursor_col = c_start
                    self.selected_rows = {r_idx}
                    self.block_selection = (r_idx, r_idx, c_start, c_end)
                    return (r_idx, c_start, c_end)
                search_from = hit + 1
        return None
