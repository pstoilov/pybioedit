"""Semi-global trace-to-reference aligner and secondary-peak heterozygote/SNP caller."""

from __future__ import annotations

from dataclasses import dataclass

from .constants import IUPAC_TO_BASES, PAIR_TO_IUPAC
from .models import ChromatogramData


@dataclass
class VariantCall:
    ref_pos: int               # 1-based ungapped reference position
    ref_base: str              # Reference nucleotide
    trace_idx: int | None      # 0-based index into ChromatogramData.bases (None for deletions)
    trace_pos: int | None      # 1-based trace base position
    called_base: str           # Primary or IUPAC heterozygous base call
    variant_type: str          # "HET_SNP" | "HOM_SNP" | "INSERTION" | "DELETION"
    primary_channel: str       # Dominant trace channel (A/C/G/T or "-")
    primary_height: int        # Fluorescence amplitude of primary peak
    secondary_channel: str     # Second-highest trace channel (or "-")
    secondary_height: int      # Fluorescence amplitude of secondary peak
    secondary_ratio: float     # secondary_height / primary_height
    phred_q: int               # Phred quality score at trace peak

    @property
    def hgvs_like(self) -> str:
        if self.variant_type == "DELETION":
            return f"g.{self.ref_pos}del{self.ref_base}"
        if self.variant_type == "INSERTION":
            return f"g.{self.ref_pos}_{self.ref_pos + 1}ins{self.called_base}"
        return f"g.{self.ref_pos}{self.ref_base}>{self.called_base}"


def semi_global_align(
    ref_seq: str,
    query_seq: str,
    match: int = 2,
    mismatch: int = -1,
    gap: int = -2,
) -> tuple[str, str, int]:
    """
    Semi-global (end-gap free) Needleman-Wunsch alignment.
    Leading/trailing gaps on either sequence carry zero penalty so a shorter
    Sanger read aligns cleanly inside a longer reference sequence.
    """
    ref = ref_seq.upper()
    qry = query_seq.upper()
    n, m = len(ref), len(qry)

    # DP score matrix and traceback pointers: 0=diag, 1=up (gap in qry), 2=left (gap in ref)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    tb = [[0] * (m + 1) for _ in range(n + 1)]

    for i in range(1, n + 1):
        tb[i][0] = 1
    for j in range(1, m + 1):
        tb[0][j] = 2

    for i in range(1, n + 1):
        r_ch = ref[i - 1]
        r_set = IUPAC_TO_BASES.get(r_ch, {r_ch})
        for j in range(1, m + 1):
            q_ch = qry[j - 1]
            q_set = IUPAC_TO_BASES.get(q_ch, {q_ch})
            s_diag = dp[i - 1][j - 1] + (match if (r_set & q_set) else mismatch)
            s_up = dp[i - 1][j] + gap
            s_left = dp[i][j - 1] + gap

            if s_diag >= s_up and s_diag >= s_left:
                dp[i][j] = s_diag
                tb[i][j] = 0
            elif s_up >= s_left:
                dp[i][j] = s_up
                tb[i][j] = 1
            else:
                dp[i][j] = s_left
                tb[i][j] = 2

    # Find best endpoint on bottom row (query fully aligned) or rightmost column (ref fully aligned)
    best_i, best_j = n, m
    best_score = dp[n][m]
    for i in range(n + 1):
        if dp[i][m] > best_score:
            best_score = dp[i][m]
            best_i, best_j = i, m
    for j in range(m + 1):
        if dp[n][j] > best_score:
            best_score = dp[n][j]
            best_i, best_j = n, j

    aligned_ref: list[str] = []
    aligned_qry: list[str] = []

    # Pad unaligned trailing overhangs
    i, j = n, m
    while i > best_i:
        aligned_ref.append(ref[i - 1])
        aligned_qry.append("-")
        i -= 1
    while j > best_j:
        aligned_ref.append("-")
        aligned_qry.append(qry[j - 1])
        j -= 1

    # Traceback through aligned core
    while i > 0 and j > 0:
        move = tb[i][j]
        if move == 0:
            aligned_ref.append(ref[i - 1])
            aligned_qry.append(qry[j - 1])
            i -= 1
            j -= 1
        elif move == 1:
            aligned_ref.append(ref[i - 1])
            aligned_qry.append("-")
            i -= 1
        else:
            aligned_ref.append("-")
            aligned_qry.append(qry[j - 1])
            j -= 1

    # Pad unaligned leading overhangs
    while i > 0:
        aligned_ref.append(ref[i - 1])
        aligned_qry.append("-")
        i -= 1
    while j > 0:
        aligned_ref.append("-")
        aligned_qry.append(qry[j - 1])
        j -= 1

    aligned_ref.reverse()
    aligned_qry.reverse()
    return "".join(aligned_ref), "".join(aligned_qry), best_score


def _measure_peak_channels(
    chrom: ChromatogramData, trace_idx: int, window: int = 2
) -> list[tuple[str, int]]:
    """Return channels sorted descending by peak fluorescence amplitude around trace_idx."""
    if not (0 <= trace_idx < len(chrom.peak_locs)):
        return [("A", 0), ("C", 0), ("G", 0), ("T", 0)]
    center = chrom.peak_locs[trace_idx]
    ranked: list[tuple[str, int]] = []
    for ch in ("A", "C", "G", "T"):
        arr = chrom.traces.get(ch, [])
        if not arr:
            ranked.append((ch, 0))
            continue
        lo = max(0, center - window)
        hi = min(len(arr), center + window + 1)
        amp = max(arr[lo:hi]) if lo < hi else 0
        ranked.append((ch, amp))
    ranked.sort(key=lambda item: item[1], reverse=True)
    return ranked


def call_variants_against_reference(
    chrom: ChromatogramData,
    ref_sequence: str,
    secondary_ratio_threshold: float = 0.35,
    min_phred: int = 15,
) -> tuple[str, str, list[VariantCall]]:
    """
    Align trimmed Sanger chromatogram calls to a reference sequence and detect
    heterozygous double peaks, homozygous SNPs, and indels inside the aligned overlap.
    """
    clean_ref = ref_sequence.replace("-", "").replace(".", "").upper()
    trim_l = chrom.trim_left
    trim_r = chrom.trim_right if chrom.trim_right is not None else len(chrom.bases)
    trimmed_query = "".join(chrom.bases[trim_l:trim_r])

    if not clean_ref or not trimmed_query:
        return clean_ref, trimmed_query, []

    aln_ref, aln_qry, _ = semi_global_align(clean_ref, trimmed_query)

    # Identify the internal overlap bounds (ignore free leading/trailing overhangs)
    overlap_cols = [
        idx
        for idx, (rc, qc) in enumerate(zip(aln_ref, aln_qry))
        if rc != "-" and qc != "-"
    ]
    if not overlap_cols:
        return aln_ref, aln_qry, []
    first_col, last_col = overlap_cols[0], overlap_cols[-1]

    variants: list[VariantCall] = []
    ref_pos = 0
    qry_offset = 0

    for col in range(len(aln_ref)):
        r_ch = aln_ref[col]
        q_ch = aln_qry[col]
        if r_ch != "-":
            ref_pos += 1
        if q_ch != "-":
            qry_offset += 1

        if col < first_col or col > last_col:
            continue

        # Case 1: Deletion in trace relative to reference
        if r_ch != "-" and q_ch == "-":
            variants.append(
                VariantCall(
                    ref_pos=ref_pos,
                    ref_base=r_ch,
                    trace_idx=None,
                    trace_pos=None,
                    called_base="-",
                    variant_type="DELETION",
                    primary_channel="-",
                    primary_height=0,
                    secondary_channel="-",
                    secondary_height=0,
                    secondary_ratio=0.0,
                    phred_q=0,
                )
            )
            continue

        trace_idx = trim_l + qry_offset - 1
        q_score = chrom.qualities[trace_idx] if trace_idx < len(chrom.qualities) else 30
        ranked = _measure_peak_channels(chrom, trace_idx)
        p_ch, p_amp = ranked[0]
        s_ch, s_amp = ranked[1]
        ratio = (s_amp / p_amp) if p_amp > 0 else 0.0

        # Case 2: Insertion in trace relative to reference
        if r_ch == "-" and q_ch != "-":
            if q_score >= min_phred:
                variants.append(
                    VariantCall(
                        ref_pos=ref_pos,
                        ref_base="-",
                        trace_idx=trace_idx,
                        trace_pos=trace_idx + 1,
                        called_base=q_ch,
                        variant_type="INSERTION",
                        primary_channel=p_ch,
                        primary_height=p_amp,
                        secondary_channel=s_ch,
                        secondary_height=s_amp,
                        secondary_ratio=ratio,
                        phred_q=q_score,
                    )
                )
            continue

        # Case 3: Aligned base — evaluate secondary peak ratio & reference mismatch
        is_het = p_amp > 0 and ratio >= secondary_ratio_threshold
        if is_het:
            iupac = PAIR_TO_IUPAC.get(frozenset({p_ch, s_ch}), "N")
            variants.append(
                VariantCall(
                    ref_pos=ref_pos,
                    ref_base=r_ch,
                    trace_idx=trace_idx,
                    trace_pos=trace_idx + 1,
                    called_base=iupac,
                    variant_type="HET_SNP",
                    primary_channel=p_ch,
                    primary_height=p_amp,
                    secondary_channel=s_ch,
                    secondary_height=s_amp,
                    secondary_ratio=ratio,
                    phred_q=q_score,
                )
            )
        elif q_ch != r_ch and q_score >= min_phred:
            variants.append(
                VariantCall(
                    ref_pos=ref_pos,
                    ref_base=r_ch,
                    trace_idx=trace_idx,
                    trace_pos=trace_idx + 1,
                    called_base=q_ch,
                    variant_type="HOM_SNP",
                    primary_channel=p_ch,
                    primary_height=p_amp,
                    secondary_channel=s_ch,
                    secondary_height=s_amp,
                    secondary_ratio=ratio,
                    phred_q=q_score,
                )
            )

    return aln_ref, aln_qry, variants


def format_variants_tsv(
    variants: list[VariantCall], ref_name: str, sample_name: str
) -> str:
    header = (
        "Reference\tSample\tRef_Pos\tHGVS\tType\tRef_Base\tCalled_Base\t"
        "Trace_Pos\tPrimary_Peak\tSecondary_Peak\tSecondary_Ratio\tPhred_Q"
    )
    rows = [header]
    for v in variants:
        t_pos = str(v.trace_pos) if v.trace_pos is not None else "."
        rows.append(
            f"{ref_name}\t{sample_name}\t{v.ref_pos}\t{v.hgvs_like}\t{v.variant_type}\t"
            f"{v.ref_base}\t{v.called_base}\t{t_pos}\t"
            f"{v.primary_channel}:{v.primary_height}\t{v.secondary_channel}:{v.secondary_height}\t"
            f"{v.secondary_ratio:.2f}\t{v.phred_q}"
        )
    return "\n".join(rows) + "\n"