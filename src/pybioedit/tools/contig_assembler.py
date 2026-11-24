"""Pure-Python Overlap-Layout-Consensus (OLC) assembler for small sequence sets."""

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


def find_best_overlap(
    seq_a: str,
    seq_b: str,
    min_overlap: int = 20,
    min_identity: float = 0.85,
    max_shift_slack: int = 4,
) -> tuple[int, int, int, float] | None:
    """Find best suffix-of-A to prefix-of-B overlap allowing minor shift slack.

    Returns `(b_start_offset_in_a, overlap_len, matches, identity)` where
    `b_start_offset_in_a >= 0` means `seq_b` starts at index `b_start_offset_in_a`
    along `seq_a` and extends to or past the end of `seq_a`.
    """
    a = _clean_ungapped_seq(seq_a)
    b = _clean_ungapped_seq(seq_b)
    len_a = len(a)
    len_b = len(b)
    min_ov = max(4, int(min_overlap))
    if len_a < min_ov or len_b < min_ov:
        return None

    best: tuple[float, int, int, int, float] | None = None
    min_s = 0
    max_s = min(len_a - min_ov, len_a - 1)
    slack_order = [0] + [
        d
        for mag in range(1, max(0, max_shift_slack) + 1)
        for d in (-mag, mag)
    ]

    for s in range(min_s, max_s + 1):
        ov_len = min(len_a - s, len_b)
        if ov_len < min_ov:
            continue
        if s + len_b < len_a:
            continue

        best_for_s: tuple[int, int, int] | None = None
        for d_shift in slack_order:
            eff_s = s + d_shift
            if eff_s < 0:
                continue
            eff_ov = min(len_a - eff_s, len_b)
            if eff_ov < min_ov:
                continue
            matches = 0
            for k in range(eff_ov):
                if _bases_compatible(a[eff_s + k], b[k]):
                    matches += 1
            ident_cand = matches / float(eff_ov)
            if d_shift == 0 and ident_cand >= min_identity:
                best_for_s = (matches, eff_ov, eff_s)
                break
            if best_for_s is None or (matches / float(eff_ov)) > (best_for_s[0] / float(best_for_s[1])):
                best_for_s = (matches, eff_ov, eff_s)

        if best_for_s is None:
            continue
        matches, eff_ov, eff_s_chosen = best_for_s
        ident = matches / float(eff_ov)
        if ident >= min_identity:
            weighted_score = eff_ov * ident
            if best is None or weighted_score > best[0]:
                best = (weighted_score, eff_s_chosen, eff_ov, matches, ident)

    if best is None:
        return None
    _sc, s_out, ov_out, m_out, id_out = best
    return (s_out, ov_out, m_out, id_out)


def compute_pairwise_overlaps(
    records: list[SequenceRecord],
    config: ContigAssemblyConfig | None = None,
) -> list[OverlapEdge]:
    """Compute pairwise overlap edges across input reads (optionally testing reverse-complement)."""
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
                    if best_ij is None or edge.score > best_ij.score:
                        best_ij = edge
            if best_ij is not None:
                edges.append(best_ij)

    edges.sort(key=lambda e: e.score, reverse=True)
    return edges


def build_consensus_from_aligned_records(
    aligned_records: list[SequenceRecord],
    contig_name: str,
    threshold: float = 0.60,
) -> SequenceRecord:
    """Build a consensus SequenceRecord from equal-length aligned read records."""
    if not aligned_records:
        return SequenceRecord.from_str(contig_name, "")
    aln_len = max(len(r.sequence_str) for r in aligned_records)
    cons_chars: list[str] = []

    for col in range(aln_len):
        counts: Counter[str] = Counter()
        non_gap = 0
        for rec in aligned_records:
            s = rec.sequence_str
            ch = s[col].upper() if col < len(s) else "-"
            if ch not in ("-", ".", " "):
                counts[ch] += 1
                non_gap += 1
        if non_gap == 0:
            cons_chars.append("-")
            continue
        top_base, top_cnt = counts.most_common(1)[0]
        if (top_cnt / float(non_gap)) >= threshold:
            cons_chars.append(top_base)
        else:
            cons_chars.append("N")

    return SequenceRecord.from_str(
        name=contig_name,
        seq_str="".join(cons_chars),
        description=f"Consensus from {len(aligned_records)} overlapping reads",
    )


def assemble_contigs(
    records: list[SequenceRecord],
    config: ContigAssemblyConfig | None = None,
) -> ContigAssemblyResult:
    """Assemble input reads into contigs (represented as aligned reads + consensus) and singletons."""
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

        read_rel_start: dict[int, int] = {
            seed_edge.source_idx: 0,
            seed_edge.target_idx: seed_edge.target_start_offset,
        }
        read_rc: dict[int, bool] = {
            seed_edge.source_idx: False,
            seed_edge.target_idx: seed_edge.target_revcomp,
        }
        placed.update([seed_edge.source_idx, seed_edge.target_idx])
        contig_edges: list[OverlapEdge] = [seed_edge]

        progressed = True
        while progressed:
            progressed = False
            for e in edges:
                if e.source_idx in placed and e.target_idx in placed:
                    continue
                if e.source_idx in placed and e.target_idx not in placed:
                    src_off = read_rel_start[e.source_idx]
                    src_rc = read_rc[e.source_idx]
                    tgt_rc = (not e.target_revcomp) if src_rc else e.target_revcomp
                    read_rel_start[e.target_idx] = src_off + e.target_start_offset
                    read_rc[e.target_idx] = tgt_rc
                    placed.add(e.target_idx)
                    contig_edges.append(e)
                    progressed = True
                    break
                if e.target_idx in placed and e.source_idx not in placed:
                    tgt_off = read_rel_start[e.target_idx]
                    tgt_rc = read_rc[e.target_idx]
                    src_rc = tgt_rc if not e.target_revcomp else (not tgt_rc)
                    read_rel_start[e.source_idx] = tgt_off - e.target_start_offset
                    read_rc[e.source_idx] = src_rc
                    placed.add(e.source_idx)
                    contig_edges.append(e)
                    progressed = True
                    break

        min_off = min(read_rel_start.values())
        normalized_offsets: dict[int, int] = {
            r_idx: off - min_off for r_idx, off in read_rel_start.items()
        }

        oriented_seqs: dict[int, str] = {}
        for r_idx in sorted(normalized_offsets.keys()):
            raw_seq = _clean_ungapped_seq(records[r_idx].sequence_str)
            oriented_seqs[r_idx] = (
                _reverse_complement_str(raw_seq) if read_rc.get(r_idx, False) else raw_seq
            )

        total_aln_len = max(
            normalized_offsets[r_idx] + len(oriented_seqs[r_idx])
            for r_idx in normalized_offsets
        )

        aligned_reads: list[SequenceRecord] = []
        final_offsets: dict[str, int] = {}
        final_rc: set[str] = set()
        for r_idx in sorted(normalized_offsets.keys()):
            orig_rec = records[r_idx]
            off = normalized_offsets[r_idx]
            oseq = oriented_seqs[r_idx]
            is_rc = bool(read_rc.get(r_idx, False))
            disp_name = f"{orig_rec.name}-" if is_rc else f"{orig_rec.name}+"
            padded = ("-" * off) + oseq + ("-" * max(0, total_aln_len - (off + len(oseq))))
            aligned_reads.append(
                SequenceRecord.from_str(
                    name=disp_name,
                    seq_str=padded,
                    description=orig_rec.description,
                )
            )
            final_offsets[disp_name] = off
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
