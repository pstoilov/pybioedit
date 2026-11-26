"""Toolkit-agnostic SequenceEditorController for single-sequence editing, undo/redo, and annotations."""

from __future__ import annotations

from ..models import SequenceAnnotation, SequenceRecord


class SequenceEditorController:
    """Headless state & editing controller for a single annotated SequenceRecord."""

    def __init__(self, record: SequenceRecord, max_history: int = 50):
        self.record: SequenceRecord = record.clone()
        self.max_history: int = max(5, int(max_history))
        self.undo_stack: list[tuple[list[str], list[SequenceAnnotation]]] = []
        self.redo_stack: list[tuple[list[str], list[SequenceAnnotation]]] = []

        self.cursor_pos: int = 0
        self.selection: tuple[int, int] | None = None

    def push_undo(self) -> None:
        self.undo_stack.append(
            (list(self.record.seq), [a.clone() for a in self.record.annotations])
        )
        if len(self.undo_stack) > self.max_history:
            self.undo_stack.pop(0)
        self.redo_stack.clear()

    def _restore_snapshot(self, snap: tuple[list[str], list[SequenceAnnotation]]) -> None:
        seq_list, anns = snap
        self.record.seq = list(seq_list)
        self.record.annotations = [a.clone() for a in anns]
        self.cursor_pos = max(0, min(self.cursor_pos, len(self.record.seq)))
        self.selection = None

    def undo(self) -> bool:
        if not self.undo_stack:
            return False
        self.redo_stack.append(
            (list(self.record.seq), [a.clone() for a in self.record.annotations])
        )
        if len(self.redo_stack) > self.max_history:
            self.redo_stack.pop(0)
        self._restore_snapshot(self.undo_stack.pop())
        return True

    def redo(self) -> bool:
        if not self.redo_stack:
            return False
        self.undo_stack.append(
            (list(self.record.seq), [a.clone() for a in self.record.annotations])
        )
        if len(self.undo_stack) > self.max_history:
            self.undo_stack.pop(0)
        self._restore_snapshot(self.redo_stack.pop())
        return True

    def normalized_selection(self) -> tuple[int, int] | None:
        if self.selection is None or not self.record.seq:
            return None
        s, e = self.selection
        n = len(self.record.seq)
        lo = max(0, min(s, e, n - 1))
        hi = max(0, min(max(s, e), n - 1))
        return (lo, hi)

    def insert_text(self, text: str, overwrite: bool = False) -> bool:
        clean = "".join(ch for ch in (text or "") if not ch.isspace())
        if not clean:
            return False
        self.push_undo()
        sel = self.normalized_selection()
        if sel is not None:
            lo, hi = sel
            del self.record.seq[lo : hi + 1]
            self.cursor_pos = lo
            self.selection = None

        pos = max(0, min(self.cursor_pos, len(self.record.seq)))
        if overwrite and sel is None:
            end_pos = pos + len(clean)
            if end_pos > len(self.record.seq):
                self.record.seq.extend(["-"] * (end_pos - len(self.record.seq)))
            self.record.seq[pos:end_pos] = list(clean)
        else:
            self.record.seq[pos:pos] = list(clean)
        self.cursor_pos = pos + len(clean)
        return True

    def delete_selection_or_char(self, backspace: bool = False) -> bool:
        sel = self.normalized_selection()
        if sel is not None:
            lo, hi = sel
            self.push_undo()
            del self.record.seq[lo : hi + 1]
            self.cursor_pos = lo
            self.selection = None
            return True
        target = self.cursor_pos - 1 if backspace else self.cursor_pos
        if not (0 <= target < len(self.record.seq)):
            return False
        self.push_undo()
        self.record.seq.pop(target)
        if backspace:
            self.cursor_pos = max(0, self.cursor_pos - 1)
        return True

    def copy_selection_text(self) -> str:
        sel = self.normalized_selection()
        if sel is None:
            return ""
        lo, hi = sel
        return "".join(self.record.seq[lo : hi + 1])

    def cut_selection_text(self) -> str:
        txt = self.copy_selection_text()
        if not txt:
            return ""
        self.delete_selection_or_char(backspace=False)
        return txt

    def add_annotation(self, ann: SequenceAnnotation) -> int:
        self.push_undo()
        self.record.annotations.append(ann.clone())
        return len(self.record.annotations) - 1

    def update_annotation(self, ann_index: int, ann: SequenceAnnotation) -> bool:
        if not (0 <= ann_index < len(self.record.annotations)):
            return False
        self.push_undo()
        self.record.annotations[ann_index] = ann.clone()
        return True

    def delete_annotation(self, ann_index: int) -> bool:
        if not (0 <= ann_index < len(self.record.annotations)):
            return False
        self.push_undo()
        self.record.annotations.pop(ann_index)
        return True

    def find_motif(self, query: str, start_pos: int = 0) -> tuple[int, int] | None:
        q = (query or "").strip().upper()
        if not q:
            return None
        haystack = self.record.sequence_str.upper()
        idx = haystack.find(q, max(0, start_pos))
        if idx < 0 and start_pos > 0:
            idx = haystack.find(q, 0)
        if idx < 0:
            return None
        self.selection = (idx, idx + len(q) - 1)
        self.cursor_pos = idx
        return self.selection
