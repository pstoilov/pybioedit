"""Toolkit-agnostic TraceController for Sanger chromatogram peak editing and trimming."""

from __future__ import annotations

from ..models import ChromatogramData, SequenceRecord

VALID_IUPAC_BASES = set("ACGTRYSWKMBDHVN")


class TraceController:
    """Headless state & editing controller for a Sanger ChromatogramData object."""

    def __init__(self, chrom: ChromatogramData):
        self.chrom: ChromatogramData = chrom
        self.selected_peak: int = 0
        self.last_clicked_sample: int = 0

    def infer_dominant_base_at_sample(self, sample_pos: int) -> str:
        """Inspect trace channel heights around `sample_pos` and return the strongest base."""
        best_base = "N"
        best_val = -1
        for base in ("A", "C", "G", "T"):
            arr = self.chrom.traces.get(base) or []
            if 0 <= sample_pos < len(arr):
                val = arr[sample_pos]
                if val > best_val:
                    best_val = val
                    best_base = base
        return best_base

    def change_base_call(self, new_base: str, peak_idx: int | None = None) -> bool:
        """Change the base call at `peak_idx` (or `self.selected_peak`) to a valid IUPAC code."""
        ch = (new_base or "").strip().upper()
        if ch not in VALID_IUPAC_BASES:
            return False
        idx = self.selected_peak if peak_idx is None else peak_idx
        if not self.chrom.bases and idx == 0:
            self.chrom.bases.append(ch)
            self.chrom.peak_locs.append(max(0, self.last_clicked_sample))
            self.chrom.qualities.append(25)
            self.chrom.trim_right = len(self.chrom.bases)
            self.chrom.edited_indices.add(0)
            self.selected_peak = 0
            return True
        if not (0 <= idx < len(self.chrom.bases)):
            return False
        self.chrom.bases[idx] = ch
        self.chrom.edited_indices.add(idx)
        self.selected_peak = idx
        return True

    def add_base_at_sample(self, sample_pos: int, base_ch: str = "AUTO") -> int:
        """Insert a missed/uncalled base at `sample_pos` in sorted peak-location order."""
        n_samp = max(0, self.chrom.num_samples)
        clamped_sample = (
            max(0, min(max(0, n_samp - 1), int(sample_pos)))
            if n_samp > 0
            else max(0, int(sample_pos))
        )

        ch = (base_ch or "N").strip().upper()
        if ch == "AUTO":
            ch = self.infer_dominant_base_at_sample(clamped_sample)
        elif ch not in VALID_IUPAC_BASES:
            ch = "N"

        insert_idx = 0
        while (
            insert_idx < len(self.chrom.peak_locs)
            and self.chrom.peak_locs[insert_idx] < clamped_sample
        ):
            insert_idx += 1

        while len(self.chrom.qualities) < len(self.chrom.peak_locs):
            self.chrom.qualities.append(25)

        inferred_q = 25
        if 0 <= clamped_sample < len(self.chrom.qualities):
            inferred_q = self.chrom.qualities[clamped_sample]

        self.chrom.bases.insert(insert_idx, ch)
        self.chrom.peak_locs.insert(insert_idx, clamped_sample)
        self.chrom.qualities.insert(insert_idx, inferred_q)
        if self.chrom.trim_right is not None:
            self.chrom.trim_right = max(self.chrom.trim_right, insert_idx + 1)

        self.chrom.edited_indices = {
            i + 1 if i >= insert_idx else i for i in self.chrom.edited_indices
        }
        self.chrom.edited_indices.add(insert_idx)
        self.selected_peak = insert_idx
        self.last_clicked_sample = clamped_sample
        return insert_idx

    def delete_selected_peak(self) -> bool:
        if not (0 <= self.selected_peak < len(self.chrom.bases)):
            return False
        idx = self.selected_peak
        del self.chrom.bases[idx]
        if idx < len(self.chrom.peak_locs):
            del self.chrom.peak_locs[idx]
        if idx < len(self.chrom.qualities):
            del self.chrom.qualities[idx]
        if self.chrom.trim_right is not None:
            self.chrom.trim_right = min(self.chrom.trim_right, len(self.chrom.bases))
        self.chrom.edited_indices = {
            i - 1 if i > idx else i for i in self.chrom.edited_indices if i != idx
        }
        self.selected_peak = max(0, min(self.selected_peak, len(self.chrom.bases) - 1))
        return True

    def reverse_complement(self) -> None:
        total_b = len(self.chrom.bases)
        self.chrom.reverse_complement()
        if total_b > 0:
            self.selected_peak = max(0, total_b - 1 - self.selected_peak)

    def auto_trim_quality(self, min_q: int = 20) -> None:
        self.chrom.auto_trim_quality(min_q=min_q)

    def reset_trim(self) -> None:
        self.chrom.trim_left = 0
        self.chrom.trim_right = len(self.chrom.bases)

    def to_sequence_record(self, trimmed: bool = True) -> SequenceRecord:
        seq_str = self.chrom.trimmed_sequence if trimmed else "".join(self.chrom.bases)
        return SequenceRecord.from_str(self.chrom.name, seq_str)
