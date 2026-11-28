"""Pure-Python Gapped Overlap-Layout-Consensus (OLC) assembler for small sequence sets."""

from __future__ import annotations

from collections import Counter

from ..constants import COMPLEMENT_MAP
from ..models import (
    AssembledContig,
    ContigAssemblyConfig,
    ContigAssemblyResult,
    OverlapEdge,
    SequenceRecord,
)


def _clean_ungapped_seq(seq: str) -> str:
    """Return uppercase ungapped sequence characters (converting U -> T for nucleic comparisons)."""
    return "".join(ch for ch in (seq or "").upper() if ch not in ("-", ".", " ", "\n", "\r", "\t"))


def _reverse_complement_str(seq: str) -> str:
    cleaned = _clean_ungapped_seq(seq)
    return cleaned.translate(COMPLEMENT_MAP)[::-1]


def _bases_compatible(a: str, b: str) -> bool:
    if a == b:
        return True
    if a == "N" or b == "N":
        return True
    if (a == "U" and b == "T") or (a == "T" and b == "U"):
        return True
    return False


def _find_candidate_offsets(
    a: str,
    b: str,
    k: int = 8,
    max_candidates: int = 6,
    non_negative_only: bool = False,
) -> list[int]:
    """Use k-mer hits to identify top candidate diagonal offsets (pos_a - pos_b)."""
    len_a = len(a)
    len_b = len(b)
    if len_a < k or len_b < k:
        return [0]

    index: dict[str, list[int]] = {}
    for i in range(len_a - k + 1):
        km = a[i : i + k]
        bucket = index.get(km)
        if bucket is None:
            index[km] = [i]
        elif len(bucket) < 20:
            bucket.append(i)

    bin_size = 4
    bin_votes: Counter[int] = Counter()
    bin_sum: dict[int, int] = {}
    for j in range(len_b - k + 1):
        km = b[j : j + k]
        hits = index.get(km)
        if not hits:
            continue
        for i in hits:
            off = i - j
            if non_negative_only and off < -4:
                continue
            b_id = off // bin_size
            bin_votes[b_id] += 1
            bin_sum[b_id] = bin_sum.get(b_id, 0) + off

    if not bin_votes:
        return []

    candidates: list[int] = []
    for b_id, _cnt in bin_votes.most_common(max_candidates * 2):
        avg_off = int(round(bin_sum[b_id] / float(bin_votes[b_id])))
        if non_negative_only and avg_off < 0:
            avg_off = 0
        if all(abs(avg_off - prev) > 6 for prev in candidates):
            candidates.append(avg_off)
            if len(candidates) >= max_candidates:
                break
    return candidates


def _banded_semiglobal_align(
    a: str,
    b: str,
    center_offset: int,
    band_width: int = 16,
    match_score: int = 2,
    mismatch_penalty: int = -3,
    gap_penalty: int = -4,
) -> tuple[str, str, int, int, int, float, int]:
    """Banded semi-global (free end-gaps) alignment around diagonal `i - j == center_offset`.

    Returns `(aln_a, aln_b, b_start_offset_in_a, ov_len, matches, identity, raw_score)`.
    """
    m = len(a)
    n = len(b)
    w = max(8, int(band_width))
    neg_inf = -10**9

    # For each row i in 0..m, valid j is in [j_lo[i], j_hi[i]]
    j_lo: list[int] = [0] * (m + 1)
    j_hi: list[int] = [0] * (m + 1)
    dp: list[list[int]] = []
    tb: list[bytearray] = []  # 0=diag, 1=up (gap in b), 2=left (gap in a)

    for i in range(m + 1):
        lo = max(0, i - center_offset - w)
        hi = min(n, i - center_offset + w)
        j_lo[i] = lo
        j_hi[i] = hi
        width = max(0, hi - lo + 1)
        dp.append([neg_inf] * width)
        tb.append(bytearray(width))

    # Free leading gaps: dp[0][j] = 0 and dp[i][0] = 0
    if j_lo[0] <= j_hi[0]:
        row0 = dp[0]
        for idx in range(len(row0)):
            row0[idx] = 0
    for i in range(1, m + 1):
        if j_lo[i] == 0 and j_hi[i] >= 0:
            dp[i][0] = 0

    for i in range(1, m + 1):
        lo = j_lo[i]
        hi = j_hi[i]
        if lo > hi:
            continue
        prev_lo = j_lo[i - 1]
        prev_hi = j_hi[i - 1]
        prev_dp = dp[i - 1]
        cur_dp = dp[i]
        cur_tb = tb[i]
        ai = a[i - 1]

        start_j = max(1, lo)
        for j in range(start_j, hi + 1):
            best_s = neg_inf
            best_d = 0

            # Diagonal (i-1, j-1)
            if prev_lo <= j - 1 <= prev_hi:
                s_diag = prev_dp[j - 1 - prev_lo] + (
                    match_score if _bases_compatible(ai, b[j - 1]) else mismatch_penalty
                )
                best_s = s_diag
                best_d = 0

            # Up (i-1, j) -> gap in b
            if prev_lo <= j <= prev_hi:
                s_up = prev_dp[j - prev_lo] + gap_penalty
                if s_up > best_s:
                    best_s = s_up
                    best_d = 1

            # Left (i, j-1) -> gap in a
            if j - 1 >= lo:
                s_left = cur_dp[j - 1 - lo] + gap_penalty
                if s_left > best_s:
                    best_s = s_left
                    best_d = 2

            cur_dp[j - lo] = best_s
            cur_tb[j - lo] = best_d

    # Free trailing gaps: best score along bottom row (i == m) or right column (j == n)
    best_end_score = neg_inf
    end_i = m
    end_j = n

    if j_lo[m] <= j_hi[m]:
        row_m = dp[m]
        lo_m = j_lo[m]
        for j in range(lo_m, j_hi[m] + 1):
            val = row_m[j - lo_m]
            if val > best_end_score:
                best_end_score = val
                end_i = m
                end_j = j

    for i in range(1, m + 1):
        if j_lo[i] <= n <= j_hi[i]:
            val = dp[i][n - j_lo[i]]
            if val > best_end_score:
                best_end_score = val
                end_i = i
                end_j = n

    if best_end_score <= neg_inf // 2:
        return ("", "", 0, 0, 0, 0.0, neg_inf)

    # Traceback through the overlap region
    ov_a: list[str] = []
    ov_b: list[str] = []
    ci = end_i
    cj = end_j
    matches = 0
    while ci > 0 and cj > 0:
        d = tb[ci][cj - j_lo[ci]]
        if d == 0:
            ca = a[ci - 1]
            cb = b[cj - 1]
            ov_a.append(ca)
            ov_b.append(cb)
            if _bases_compatible(ca, cb):
                matches += 1
            ci -= 1
            cj -= 1
        elif d == 1:
            ov_a.append(a[ci - 1])
            ov_b.append("-")
            ci -= 1
        else:
            ov_a.append("-")
            ov_b.append(b[cj - 1])
            cj -= 1

    ov_a.reverse()
    ov_b.reverse()
    ov_len = len(ov_a)
    ident = (matches / float(ov_len)) if ov_len > 0 else 0.0
    b_start_offset = ci - cj

    # Reconstruct full semi-global alignment including leading & trailing overhangs
    lead_a = a[:ci] + ("-" * cj)
    lead_b = ("-" * ci) + b[:cj]
    tail_a = a[end_i:] + ("-" * (n - end_j))
    tail_b = ("-" * (m - end_i)) + b[end_j:]

    aln_a = lead_a + "".join(ov_a) + tail_a
    aln_b = lead_b + "".join(ov_b) + tail_b
    return (aln_a, aln_b, b_start_offset, ov_len, matches, ident, best_end_score)


def _align_pair_best(
    seq_a: str,
    seq_b: str,
    min_overlap: int = 20,
    min_identity: float = 0.85,
    max_shift_slack: int = 4,
    non_negative_only: bool = False,
) -> tuple[str, str, int, int, int, float] | None:
    """Find best gapped semi-global alignment between `seq_a` and `seq_b`."""
    a = _clean_ungapped_seq(seq_a)
    b = _clean_ungapped_seq(seq_b)
    min_ov = max(4, int(min_overlap))
    if len(a) < min_ov or len(b) < min_ov:
        return None

    k = min(8, max(4, min_ov // 3))
    band_w = max(12, int(max_shift_slack) * 3)
    candidates = _find_candidate_offsets(
        a, b, k=k, max_candidates=6, non_negative_only=non_negative_only
    )
    if not candidates:
        return None

    best: tuple[float, str, str, int, int, int, float] | None = None
    for off in candidates:
        aln_a, aln_b, b_start_off, ov_len, matches, ident, _raw = _banded_semiglobal_align(
            a, b, center_offset=off, band_width=band_w
        )
        if non_negative_only and b_start_off < 0:
            continue
        if ov_len < min_ov or ident < min_identity:
            continue
        if best is None or _raw > best[0]:
            best = (float(_raw), aln_a, aln_b, b_start_off, ov_len, matches, ident)

    if best is None:
        return None
    _sc, aln_a, aln_b, b_start_off, ov_len, matches, ident = best
    return (aln_a, aln_b, b_start_off, ov_len, matches, ident)


def find_best_overlap(
    seq_a: str,
    seq_b: str,
    min_overlap: int = 20,
    min_identity: float = 0.85,
    max_shift_slack: int = 4,
) -> tuple[int, int, int, float] | None:
    """Find best gapped suffix-of-A to prefix-of-B (or contained) overlap.

    Returns `(b_start_offset_in_a, overlap_len, matches, identity)` where
    `b_start_offset_in_a >= 0` means `seq_b` starts at index `b_start_offset_in_a`
    along `seq_a`. Supports insertions and deletions via banded semi-global DP.
    """
    res = _align_pair_best(
        seq_a,
        seq_b,
        min_overlap=min_overlap,
        min_identity=min_identity,
        max_shift_slack=max_shift_slack,
        non_negative_only=True,
    )
    if res is None:
        return None
    _aln_a, _aln_b, b_start_off, ov_len, matches, ident = res
    return (b_start_off, ov_len, matches, ident)


def compute_pairwise_overlaps(
    records: list[SequenceRecord],
    config: ContigAssemblyConfig | None = None,
) -> list[OverlapEdge]:
    """Compute pairwise gapped overlap edges across input reads (optionally testing reverse-complement)."""
    cfg = config or ContigAssemblyConfig()
    edges: list[OverlapEdge] = []
    n = len(records)
    for i in range(n):
        seq_i = _clean_ungapped_seq(records[i].sequence_str)
        if not seq_i:
            continue
        for j in range(n):
            if i == j:
                continue
            candidates: list[tuple[bool, str]] = [
                (False, _clean_ungapped_seq(records[j].sequence_str))
            ]
            if cfg.allow_reverse_complement:
                candidates.append((True, _reverse_complement_str(records[j].sequence_str)))

            best_ij: OverlapEdge | None = None
            for is_rc, seq_j in candidates:
                hit = find_best_overlap(
                    seq_i,
                    seq_j,
                    min_overlap=cfg.min_overlap,
                    min_identity=cfg.min_identity,
                    max_shift_slack=cfg.max_shift_slack,
                )
                if hit is not None:
                    start_off, ov_len, matches, ident = hit
                    edge = OverlapEdge(
                        source_idx=i,
                        target_idx=j,
                        target_start_offset=start_off,
                        overlap_len=ov_len,
                        matches=matches,
                        identity=ident,
                        target_revcomp=is_rc,
                    )
                    # Penalize mismatches/gaps so exact overlaps beat longer gapped palindromic hits
                    def _edge_rank(ed: OverlapEdge) -> float:
                        return 2.0 * ed.matches - 3.0 * (ed.overlap_len - ed.matches)
                    if best_ij is None or _edge_rank(edge) > _edge_rank(best_ij):
                        best_ij = edge
            if best_ij is not None:
                edges.append(best_ij)

    edges.sort(
        key=lambda e: (2.0 * e.matches - 3.0 * (e.overlap_len - e.matches), not e.target_revcomp, e.score),
        reverse=True,
    )
    return edges


def _compute_consensus_chars(
    rows: list[list[str]],
    threshold: float = 0.60,
    for_alignment: bool = False,
) -> list[str]:
    """Compute internal-gap-aware consensus characters from equal-length aligned character rows."""
    if not rows:
        return []
    aln_len = max(len(r) for r in rows)
    spans: list[tuple[int, int]] = []
    for r in rows:
        first = -1
        last = -1
        for idx, ch in enumerate(r):
            if ch not in ("-", ".", " "):
                if first == -1:
                    first = idx
                last = idx
        spans.append((first, last))

    cons_chars: list[str] = []
    for col in range(aln_len):
        counts: Counter[str] = Counter()
        non_gap = 0
        internal_gap = 0
        for r, (first, last) in zip(rows, spans):
            if first == -1 or col < first or col > last:
                continue
            ch = r[col].upper() if col < len(r) else "-"
            if ch in ("-", ".", " "):
                internal_gap += 1
            else:
                counts[ch] += 1
                non_gap += 1

        total_cov = non_gap + internal_gap
        if total_cov == 0 or non_gap == 0:
            cons_chars.append("-")
            continue
        if internal_gap > non_gap:
            cons_chars.append("-")
            continue
        top_base, top_cnt = counts.most_common(1)[0]
        if for_alignment or (top_cnt / float(total_cov)) >= threshold:
            cons_chars.append(top_base)
        else:
            cons_chars.append("N")
    return cons_chars


def build_consensus_from_aligned_records(
    aligned_records: list[SequenceRecord],
    contig_name: str,
    threshold: float = 0.60,
) -> SequenceRecord:
    """Build an internal-gap-aware consensus SequenceRecord from equal-length aligned read records."""
    if not aligned_records:
        return SequenceRecord.from_str(contig_name, "")
    rows = [list(rec.sequence_str) for rec in aligned_records]
    cons_chars = _compute_consensus_chars(rows, threshold=threshold)
    return SequenceRecord.from_str(
        name=contig_name,
        seq_str="".join(cons_chars),
        description=f"Consensus from {len(aligned_records)} overlapping reads",
    )


def _merge_read_into_msa(
    msa_rows: list[list[str]],
    read_seq: str,
    cfg: ContigAssemblyConfig,
) -> bool:
    """Align `read_seq` against the current MSA consensus and propagate any inserted gap columns."""
    cons_chars = _compute_consensus_chars(
        msa_rows, threshold=cfg.consensus_threshold, for_alignment=True
    )
    cons_ungapped_chars: list[str] = []
    cons_to_msa_col: list[int] = []
    for col_idx, ch in enumerate(cons_chars):
        if ch not in ("-", ".", " "):
            cons_ungapped_chars.append(ch)
            cons_to_msa_col.append(col_idx)

    cons_ungapped = "".join(cons_ungapped_chars)
    if not cons_ungapped:
        return False

    hit = _align_pair_best(
        cons_ungapped,
        read_seq,
        min_overlap=cfg.min_overlap,
        min_identity=cfg.min_identity,
        max_shift_slack=cfg.max_shift_slack,
        non_negative_only=False,
    )
    if hit is None:
        return False

    aln_cons, aln_read, _b_off, _ov_len, _matches, _ident = hit

    # Build new MSA columns by walking aln_cons/aln_read alongside existing MSA columns
    n_existing = len(msa_rows)
    old_len = len(msa_rows[0]) if msa_rows else 0
    new_existing: list[list[str]] = [[] for _ in range(n_existing)]
    new_read_row: list[str] = []

    cons_pos = 0
    msa_col = 0
    for c_ch, r_ch in zip(aln_cons, aln_read):
        if c_ch != "-":
            target_col = cons_to_msa_col[cons_pos]
            # Emit any intermediate minority-insertion columns from existing MSA before target_col
            while msa_col < target_col:
                for ri in range(n_existing):
                    new_existing[ri].append(msa_rows[ri][msa_col])
                new_read_row.append("-")
                msa_col += 1
            # Emit target_col aligned with r_ch
            for ri in range(n_existing):
                new_existing[ri].append(msa_rows[ri][msa_col])
            new_read_row.append(r_ch)
            msa_col += 1
            cons_pos += 1
        else:
            # Insertion in new read (or leading/trailing overhang of new read) -> gap column in existing rows
            for ri in range(n_existing):
                new_existing[ri].append("-")
            new_read_row.append(r_ch)

    # Flush any trailing minority-insertion columns in existing MSA
    while msa_col < old_len:
        for ri in range(n_existing):
            new_existing[ri].append(msa_rows[ri][msa_col])
        new_read_row.append("-")
        msa_col += 1

    msa_rows[:] = new_existing
    msa_rows.append(new_read_row)
    return True


def assemble_contigs(
    records: list[SequenceRecord],
    config: ContigAssemblyConfig | None = None,
) -> ContigAssemblyResult:
    """Assemble input reads into gapped contigs (aligned reads + consensus) and singletons."""
    cfg = config or ContigAssemblyConfig()
    n = len(records)
    if n == 0:
        return ContigAssemblyResult()

    edges = compute_pairwise_overlaps(records, cfg)
    placed: set[int] = set()
    contigs: list[AssembledContig] = []

    for seed_edge in edges:
        if seed_edge.source_idx in placed or seed_edge.target_idx in placed:
            continue

        contig_read_indices: list[int] = [seed_edge.source_idx]
        read_rc: dict[int, bool] = {seed_edge.source_idx: False}
        msa_rows: list[list[str]] = [list(_clean_ungapped_seq(records[seed_edge.source_idx].sequence_str))]
        placed.add(seed_edge.source_idx)
        contig_edges: list[OverlapEdge] = []

        # Try placing seed_edge.target_idx first
        tgt_raw = _clean_ungapped_seq(records[seed_edge.target_idx].sequence_str)
        tgt_seq = _reverse_complement_str(tgt_raw) if seed_edge.target_revcomp else tgt_raw
        if _merge_read_into_msa(msa_rows, tgt_seq, cfg):
            contig_read_indices.append(seed_edge.target_idx)
            read_rc[seed_edge.target_idx] = seed_edge.target_revcomp
            placed.add(seed_edge.target_idx)
            contig_edges.append(seed_edge)
        else:
            placed.remove(seed_edge.source_idx)
            continue

        # Greedily extend contig with remaining connected reads
        progressed = True
        while progressed:
            progressed = False
            for e in edges:
                if e.source_idx in placed and e.target_idx in placed:
                    continue
                if e.source_idx in read_rc and e.target_idx not in placed:
                    src_rc = read_rc[e.source_idx]
                    cand_rc = (not e.target_revcomp) if src_rc else e.target_revcomp
                    raw_s = _clean_ungapped_seq(records[e.target_idx].sequence_str)
                    oseq = _reverse_complement_str(raw_s) if cand_rc else raw_s
                    if _merge_read_into_msa(msa_rows, oseq, cfg):
                        contig_read_indices.append(e.target_idx)
                        read_rc[e.target_idx] = cand_rc
                        placed.add(e.target_idx)
                        contig_edges.append(e)
                        progressed = True
                        break
                elif e.target_idx in read_rc and e.source_idx not in placed:
                    tgt_rc = read_rc[e.target_idx]
                    cand_rc = tgt_rc if not e.target_revcomp else (not tgt_rc)
                    raw_s = _clean_ungapped_seq(records[e.source_idx].sequence_str)
                    oseq = _reverse_complement_str(raw_s) if cand_rc else raw_s
                    if _merge_read_into_msa(msa_rows, oseq, cfg):
                        contig_read_indices.append(e.source_idx)
                        read_rc[e.source_idx] = cand_rc
                        placed.add(e.source_idx)
                        contig_edges.append(e)
                        progressed = True
                        break

        # Sort output rows by original input read index for deterministic display
        order = sorted(range(len(contig_read_indices)), key=lambda k: contig_read_indices[k])
        aligned_reads: list[SequenceRecord] = []
        final_offsets: dict[str, int] = {}
        final_rc: set[str] = set()
        for k in order:
            r_idx = contig_read_indices[k]
            orig_rec = records[r_idx]
            row_str = "".join(msa_rows[k])
            is_rc = bool(read_rc.get(r_idx, False))
            disp_name = f"{orig_rec.name}-" if is_rc else f"{orig_rec.name}+"
            first_non_gap = next((idx for idx, ch in enumerate(row_str) if ch != "-"), 0)
            aligned_reads.append(
                SequenceRecord.from_str(
                    name=disp_name,
                    seq_str=row_str,
                    description=orig_rec.description,
                )
            )
            final_offsets[disp_name] = first_non_gap
            if is_rc:
                final_rc.add(disp_name)

        contig_idx = len(contigs) + 1
        contig_label = f"Contig_{contig_idx}"
        consensus_rec = build_consensus_from_aligned_records(
            aligned_reads,
            contig_name=f"{contig_label}_Consensus",
            threshold=cfg.consensus_threshold,
        )
        contigs.append(
            AssembledContig(
                contig_id=contig_label,
                read_records=aligned_reads,
                consensus_record=consensus_rec,
                read_offsets=final_offsets,
                revcomp_reads=final_rc,
                overlap_edges=contig_edges,
            )
        )

    singletons = [records[i] for i in range(n) if i not in placed]
    return ContigAssemblyResult(
        contigs=contigs,
        singleton_records=singletons,
        edges=edges,
    )
