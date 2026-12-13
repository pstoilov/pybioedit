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
        self.is_dirty: bool = False

    def push_undo(self) -> None:
        self.undo_stack.append(
            (list(self.record.seq), [a.clone() for a in self.record.annotations])
        )
        if len(self.undo_stack) > self.max_history:
            self.undo_stack.pop(0)
        self.redo_stack.clear()
        self.is_dirty = True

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
        self.is_dirty = True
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
        self.is_dirty = True
        return True

    def mark_clean(self) -> None:
        self.is_dirty = False

    def mark_dirty(self) -> None:
        self.is_dirty = True

    def normalized_selection(self) -> tuple[int, int] | None:
        if self.selection is None or not self.record.seq:
            return None
        s, e = self.selection
        n = len(self.record.seq)
        lo = max(0, min(s, e, n - 1))
        hi = max(0, min(max(s, e), n - 1))
        return (lo, hi)

    def annotations_spanning_insert_pos(self, pos_0: int) -> list[int]:
        """Return indices of annotations whose interior contains 0-based insertion point `pos_0`.

        Inserting before 0-based index `pos_0` lies strictly inside a 1-based segment
        `(s, e)` when `s <= pos_0 < e` (i.e., between bases `s` and `e`, not at either boundary).
        """
        n = len(self.record.seq)
        hits: list[int] = []
        for idx, ann in enumerate(self.record.annotations):
            segs = ann.resolved_segments(n)
            if any(s <= pos_0 < e for s, e in segs):
                hits.append(idx)
        return hits

    def _shift_annotations_for_delete(self, del_start_0: int, del_len: int) -> None:
        """Shift downstream annotations left and shorten/remove annotations overlapping [d1..d2]."""
        if del_len <= 0 or not self.record.annotations:
            return
        old_n = len(self.record.seq) + del_len
        d1 = del_start_0 + 1
        d2 = del_start_0 + del_len
        updated: list[SequenceAnnotation] = []
        for ann in self.record.annotations:
            segs = ann.resolved_segments(old_n)
            if not segs:
                continue
            new_segs: list[tuple[int, int]] = []
            for s, e in segs:
                if e < d1:
                    new_segs.append((s, e))
                elif s > d2:
                    new_segs.append((s - del_len, e - del_len))
                elif s >= d1 and e <= d2:
                    continue
                else:
                    ns = s if s < d1 else d1
                    ne = (d1 - 1) if e <= d2 else (e - del_len)
                    if ns <= ne:
                        new_segs.append((ns, ne))
            if new_segs:
                cloned = ann.clone()
                cloned.segments = new_segs
                cloned.start = new_segs[0][0]
                cloned.end = new_segs[-1][1]
                cloned.wrap_around = any(a > b for a, b in new_segs)
                updated.append(cloned)
        self.record.annotations = updated

    def _shift_annotations_for_insert(
        self,
        pos_0: int,
        ins_len: int,
        interior_mode: str = "extend",
    ) -> None:
        """Shift downstream annotations by `+ins_len`; extend or split annotations containing `pos_0`."""
        if ins_len <= 0 or not self.record.annotations:
            return
        old_n = max(0, len(self.record.seq) - ins_len)
        mode = "split" if str(interior_mode).strip().lower() == "split" else "extend"
        updated: list[SequenceAnnotation] = []
        for ann in self.record.annotations:
            segs = ann.resolved_segments(old_n)
            if not segs:
                updated.append(ann)
                continue
            split_idx = next((i for i, (s, e) in enumerate(segs) if s <= pos_0 < e), None)
            if split_idx is None:
                new_segs = [
                    (s + ins_len, e + ins_len) if s > pos_0 else (s, e)
                    for s, e in segs
                ]
                cloned = ann.clone()
                cloned.segments = new_segs
                cloned.start = new_segs[0][0]
                cloned.end = new_segs[-1][1]
                updated.append(cloned)
            elif mode == "extend":
                new_segs = []
                for s, e in segs:
                    if s <= pos_0 < e:
                        new_segs.append((s, e + ins_len))
                    elif s > pos_0:
                        new_segs.append((s + ins_len, e + ins_len))
                    else:
                        new_segs.append((s, e))
                cloned = ann.clone()
                cloned.segments = new_segs
                cloned.start = new_segs[0][0]
                cloned.end = new_segs[-1][1]
                updated.append(cloned)
            else:
                s_mid, e_mid = segs[split_idx]
                left_segs = list(segs[:split_idx]) + [(s_mid, pos_0)]
                right_segs = [(pos_0 + 1 + ins_len, e_mid + ins_len)] + [
                    (s + ins_len, e + ins_len) for s, e in segs[split_idx + 1 :]
                ]
                left_ann = ann.clone()
                left_ann.segments = left_segs
                left_ann.start = left_segs[0][0]
                left_ann.end = left_segs[-1][1]
                left_ann.wrap_around = False

                right_ann = ann.clone()
                right_ann.segments = right_segs
                right_ann.start = right_segs[0][0]
                right_ann.end = right_segs[-1][1]
                right_ann.wrap_around = False

                updated.append(left_ann)
                updated.append(right_ann)
        self.record.annotations = updated

    def insert_text(
        self,
        text: str,
        overwrite: bool = False,
        interior_feature_mode: str = "extend",
    ) -> bool:
        clean = "".join(ch for ch in (text or "") if not ch.isspace())
        if not clean:
            return False
        self.push_undo()
        sel = self.normalized_selection()
        if sel is not None:
            lo, hi = sel
            del_len = hi - lo + 1
            del self.record.seq[lo : hi + 1]
            self._shift_annotations_for_delete(lo, del_len)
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
            self._shift_annotations_for_insert(pos, len(clean), interior_mode=interior_feature_mode)
        self.cursor_pos = pos + len(clean)
        return True

    def delete_selection_or_char(self, backspace: bool = False) -> bool:
        sel = self.normalized_selection()
        if sel is not None:
            lo, hi = sel
            del_len = hi - lo + 1
            self.push_undo()
            del self.record.seq[lo : hi + 1]
            self._shift_annotations_for_delete(lo, del_len)
            self.cursor_pos = lo
            self.selection = None
            return True
        target = self.cursor_pos - 1 if backspace else self.cursor_pos
        if not (0 <= target < len(self.record.seq)):
            return False
        self.push_undo()
        self.record.seq.pop(target)
        self._shift_annotations_for_delete(target, 1)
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
