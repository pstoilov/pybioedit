"""Sanger chromatogram trace data model."""

from __future__ import annotations

from dataclasses import dataclass, field

from ..constants import COMPLEMENT_MAP


@dataclass
class ChromatogramData:
    name: str
    traces: dict[str, list[int]]
    bases: list[str]
    peak_locs: list[int]
    qualities: list[int]
    edited_indices: set[int] = field(default_factory=set)
    trim_left: int = 0
    trim_right: int | None = None

    def __post_init__(self) -> None:
        if self.trim_right is None:
            self.trim_right = len(self.bases)

    @property
    def num_samples(self) -> int:
        return max((len(v) for v in self.traces.values()), default=0)

    @property
    def max_amplitude(self) -> int:
        return max((max(arr) for arr in self.traces.values() if arr), default=1)

    @property
    def trimmed_sequence(self) -> str:
        end = self.trim_right if self.trim_right is not None else len(self.bases)
        return "".join(self.bases[self.trim_left : end])

    def auto_trim_quality(self, min_q: int = 20) -> None:
        n = len(self.qualities)
        left = 0
        while left < n and self.qualities[left] < min_q:
            left += 1
        right = n
        while right > left and self.qualities[right - 1] < min_q:
            right -= 1
        self.trim_left = left
        self.trim_right = right

    def reverse_complement(self) -> None:
        n_samp = self.num_samples
        if n_samp == 0:
            return
        self.traces = {
            "A": list(reversed(self.traces.get("T", []))),
            "T": list(reversed(self.traces.get("A", []))),
            "C": list(reversed(self.traces.get("G", []))),
            "G": list(reversed(self.traces.get("C", []))),
        }
        rc_seq = "".join(self.bases).translate(COMPLEMENT_MAP)[::-1]
        self.bases = list(rc_seq)
        self.peak_locs = [max(0, n_samp - 1 - p) for p in reversed(self.peak_locs)]
        self.qualities = list(reversed(self.qualities))

        total_b = len(self.bases)
        old_l = self.trim_left
        old_r = self.trim_right if self.trim_right is not None else total_b
        self.trim_left = max(0, total_b - old_r)
        self.trim_right = max(self.trim_left, total_b - old_l)
        self.edited_indices = {total_b - 1 - i for i in self.edited_indices}
