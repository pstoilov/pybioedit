"""Pure-Python sequence search engine supporting Exact, IUPAC Ambiguity, and Regex modes.

Supports forward and reverse-complement searching, gap-tolerant alignment coordinate
mapping, overlapping match reporting, circular origin wrap-around, and selected-row scope.
"""

from __future__ import annotations

from dataclasses import dataclass
import re
from typing import Iterable, Literal

from ..constants import COMPLEMENT_MAP
from .sequence import SequenceRecord

SearchMode = Literal["exact", "iupac", "regex"]

SEARCH_MODE_LABELS: dict[SearchMode, str] = {
    "exact": "Exact",
    "iupac": "IUPAC Ambiguity",
    "regex": "Regular Expression",
}

_DNA_IUPAC_REGEX: dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "[TU]",
    "U": "[TU]",
    "R": "[AG]",
    "Y": "[CTU]",
    "S": "[GC]",
    "W": "[ATU]",
    "K": "[GTU]",
    "M": "[AC]",
    "B": "[CGTU]",
    "D": "[AGTU]",
    "H": "[ACTU]",
    "V": "[ACG]",
    "N": "[ACGTU]",
}

_AA_IUPAC_REGEX: dict[str, str] = {
    "B": "[DN]",
    "Z": "[EQ]",
    "J": "[IL]",
    "X": "[A-Z]",
}


@dataclass(frozen=True)
class SearchMatch:
    """Single sequence match with both alignment-column and 1-based ungapped coordinates."""

    record_index: int
    record_name: str
    col_start: int        # 0-based inclusive column/index in record.seq
    col_end: int          # 0-based inclusive column/index in record.seq
    ungapped_start: int   # 1-based inclusive ungapped coordinate
    ungapped_end: int     # 1-based inclusive ungapped coordinate
    strand: Literal["+", "-"] = "+"
    matched_text: str = ""
    wraps_origin: bool = False


def reverse_complement_iupac(seq: str) -> str:
    """Return the 5'->3' reverse complement of a DNA/IUPAC string."""
    return (seq or "").upper().translate(COMPLEMENT_MAP)[::-1]


def iupac_to_regex(pattern: str, is_protein: bool = False) -> str:
    """Convert an IUPAC nucleotide or protein motif into a case-insensitive regex pattern."""
    table = _AA_IUPAC_REGEX if is_protein else _DNA_IUPAC_REGEX
    out: list[str] = []
    for ch in (pattern or "").upper():
        if ch.isspace() or ch in ("-", "."):
            continue
        out.append(table.get(ch, re.escape(ch)))
    return "".join(out)


def _find_all_spans(
    rx: re.Pattern[str],
    haystack: str,
    overlapping: bool = True,
) -> list[tuple[int, int]]:
    """Return all `(start, end)` half-open match spans in `haystack` (reporting overlapping starts)."""
    spans: list[tuple[int, int]] = []
    n = len(haystack)
    pos = 0
    while pos <= n:
        m = rx.search(haystack, pos)
        if m is None:
            break
        s, e = m.start(), m.end()
        if e > s:
            spans.append((s, e))
            pos = (s + 1) if overlapping else e
        else:
            pos = s + 1
    return spans


def search_records(
    records: list[SequenceRecord],
    query: str,
    mode: SearchMode = "exact",
    search_forward: bool = True,
    search_revcomp: bool = False,
    target_indices: Iterable[int] | None = None,
    seq_type: str = "DNA",
    ignore_gaps: bool = True,
    overlapping: bool = True,
) -> list[SearchMatch]:
    """Search `records` for `query` in `'exact'`, `'iupac'`, or `'regex'` mode.

    - In `'exact'` and `'iupac'` modes, whitespace and gap characters (`-`, `.`) in `query`
      are stripped when `ignore_gaps=True`.
    - In `'regex'` mode, `query` is compiled directly as a Python regular expression
      (case-insensitive); invalid syntax raises `ValueError`.
    - When `search_revcomp=True` on DNA records:
      * `'exact'` and `'iupac'` reverse-complement the query (preserving IUPAC ambiguity).
      * `'regex'` reverse-complements the target sequence and maps match spans back to
        forward-strand coordinates.
    - When `overlapping=True`, all overlapping match start positions are reported.
    """
    raw_query = (query or "").strip()
    if not raw_query or not records or (not search_forward and not search_revcomp):
        return []

    if target_indices is None:
        row_indices = list(range(len(records)))
    else:
        seen: set[int] = set()
        row_indices = []
        for idx in target_indices:
            if 0 <= idx < len(records) and idx not in seen:
                seen.add(idx)
                row_indices.append(idx)

    if not row_indices:
        return []

    mode_norm: SearchMode = mode if mode in ("exact", "iupac", "regex") else "exact"

    # Pre-validate regex mode up front so invalid patterns fail fast with a clear ValueError
    compiled_regex: re.Pattern[str] | None = None
    if mode_norm == "regex":
        try:
            compiled_regex = re.compile(raw_query, re.IGNORECASE)
        except re.error as exc:
            raise ValueError(f"Invalid regular expression: {exc}") from exc

    all_matches: list[SearchMatch] = []

    for r_idx in row_indices:
        rec = records[r_idx]
        is_prot = bool(rec.is_toggled_protein) or (seq_type.strip().upper() == "AA")

        # Build ungapped string and index map back to record.seq columns
        chars: list[str] = []
        col_map: list[int] = []
        for c_i, ch in enumerate(rec.seq):
            if ignore_gaps and ch in ("-", ".", " "):
                continue
            chars.append(ch.upper())
            col_map.append(c_i)
        ungapped = "".join(chars)
        L = len(ungapped)
        if L == 0:
            continue

        row_matches: list[SearchMatch] = []

        def _compile_for_strand(strand: Literal["+", "-"]) -> tuple[re.Pattern[str] | None, bool]:
            """Return `(compiled_pattern, search_on_rc_target)`."""
            if mode_norm == "regex":
                return compiled_regex, (strand == "-")
            cleaned = (
                "".join(ch for ch in raw_query.upper() if not ch.isspace() and ch not in ("-", "."))
                if ignore_gaps
                else raw_query.upper()
            )
            if not cleaned:
                return None, False
            if strand == "-":
                cleaned = reverse_complement_iupac(cleaned)
            if mode_norm == "exact":
                return re.compile(re.escape(cleaned), re.IGNORECASE), False
            return re.compile(iupac_to_regex(cleaned, is_protein=is_prot), re.IGNORECASE), False

        strands_to_run: list[Literal["+", "-"]] = []
        if search_forward:
            strands_to_run.append("+")
        if search_revcomp and not is_prot:
            strands_to_run.append("-")

        is_circular = (rec.topology == "circular") and (L > 1)

        for strand in strands_to_run:
            rx, use_rc_target = _compile_for_strand(strand)
            if rx is None:
                continue

            if not use_rc_target:
                # Forward target search (exact/iupac +/- or regex +)
                if is_circular and mode_norm in ("exact", "iupac"):
                    # Extend by len(cleaned) - 1 to catch origin-spanning hits
                    q_clean_len = len(
                        "".join(ch for ch in raw_query if not ch.isspace() and ch not in ("-", "."))
                    )
                    wrap_ext = min(L - 1, max(0, q_clean_len - 1))
                    haystack = ungapped + ungapped[:wrap_ext]
                else:
                    haystack = ungapped

                for s, e in _find_all_spans(rx, haystack, overlapping=overlapping):
                    if s >= L:
                        continue
                    wraps = e > L
                    end_u = (e - 1) % L
                    row_matches.append(
                        SearchMatch(
                            record_index=r_idx,
                            record_name=rec.name,
                            col_start=col_map[s],
                            col_end=col_map[end_u],
                            ungapped_start=s + 1,
                            ungapped_end=end_u + 1,
                            strand=strand,
                            matched_text=haystack[s:e],
                            wraps_origin=wraps,
                        )
                    )
            else:
                # Regex on reverse-complement target sequence
                rc_target = reverse_complement_iupac(ungapped)
                for rc_s, rc_e in _find_all_spans(rx, rc_target, overlapping=overlapping):
                    fwd_s = L - rc_e
                    fwd_e = L - rc_s  # exclusive
                    if fwd_s < 0 or fwd_e > L or fwd_e <= fwd_s:
                        continue
                    row_matches.append(
                        SearchMatch(
                            record_index=r_idx,
                            record_name=rec.name,
                            col_start=col_map[fwd_s],
                            col_end=col_map[fwd_e - 1],
                            ungapped_start=fwd_s + 1,
                            ungapped_end=fwd_e,
                            strand="-",
                            matched_text=rc_target[rc_s:rc_e],
                            wraps_origin=False,
                        )
                    )

        row_matches.sort(key=lambda m: (m.col_start, m.col_end, 0 if m.strand == "+" else 1))
        all_matches.extend(row_matches)

    return all_matches
