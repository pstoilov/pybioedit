"""Pure-Python genomic transcript & intron splicing utilities.

Shared across Virtual PCR (RT-PCR / spliced-exon workflows), future Cloning
reading-frame checks (Plan 002), and standalone transcript extraction tools.
Kept free of Qt dependencies per ADR-001.
"""

from __future__ import annotations

from typing import Sequence

from ..constants import COMPLEMENT_MAP
from .sequence import SequenceAnnotation, SequenceRecord

_DNA_IUPAC_BASES = frozenset("ACGTRYKMSWBDHVN")

TRANSCRIPT_CATEGORIES = frozenset(
    {
        "mrna",
        "transcript",
        "cds",
        "orf",
        "ncrna",
        "lnc_rna",
        "misc_rna",
        "primary_transcript",
    }
)
MULTI_SEGMENT_TRANSCRIPT_CATEGORIES = frozenset({"exon"})


def _clean_dna(raw: str) -> str:
    out: list[str] = []
    for ch in str(raw or "").upper():
        if ch == "U":
            ch = "T"
        if ch in _DNA_IUPAC_BASES:
            out.append(ch)
    return "".join(out)


def _revcomp(seq: str) -> str:
    return _clean_dna(seq).translate(COMPLEMENT_MAP)[::-1]


def _merge_intervals(
    intervals: Sequence[tuple[int, int]],
    *,
    merge_adjacent: bool = False,
) -> list[tuple[int, int]]:
    """Sort and merge overlapping (or optionally adjacent) 1-based inclusive intervals."""
    valid = sorted((min(s, e), max(s, e)) for s, e in intervals if s <= e)
    if not valid:
        return []
    merged: list[tuple[int, int]] = [valid[0]]
    gap = 1 if merge_adjacent else 0
    for s, e in valid[1:]:
        prev_s, prev_e = merged[-1]
        if s <= prev_e + gap:
            merged[-1] = (prev_s, max(prev_e, e))
        else:
            merged.append((s, e))
    return merged


def _subtract_intervals(
    base_segs: Sequence[tuple[int, int]],
    cutouts: Sequence[tuple[int, int]],
) -> list[tuple[int, int]]:
    """Subtract 1-based inclusive `cutouts` (introns) from `base_segs`."""
    current = _merge_intervals(base_segs)
    if not current or not cutouts:
        return current
    merged_cuts = _merge_intervals(cutouts)
    for cs, ce in merged_cuts:
        nxt: list[tuple[int, int]] = []
        for s, e in current:
            if ce < s or cs > e:
                nxt.append((s, e))
                continue
            if cs > s:
                nxt.append((s, cs - 1))
            if ce < e:
                nxt.append((ce + 1, e))
        current = nxt
        if not current:
            break
    return current


def _intersect_intervals(
    base_segs: Sequence[tuple[int, int]],
    masks: Sequence[tuple[int, int]],
) -> list[tuple[int, int]]:
    """Intersect 1-based inclusive `base_segs` with `masks` (exons)."""
    out: list[tuple[int, int]] = []
    for bs, be in _merge_intervals(base_segs):
        for ms, me in _merge_intervals(masks):
            ov_s = max(bs, ms)
            ov_e = min(be, me)
            if ov_s <= ov_e:
                out.append((ov_s, ov_e))
    return _merge_intervals(out)


def _strands_compatible(strand_a: str | None, strand_b: str | None) -> bool:
    return strand_a is None or strand_b is None or strand_a == strand_b


def is_transcript_annotation(ann: SequenceAnnotation, seg_count: int) -> bool:
    """Return True when `ann` represents a spliced or coding transcript annotation."""
    cat = (ann.category or "").strip().lower()
    if cat in TRANSCRIPT_CATEGORIES:
        return True
    if seg_count > 1 and cat in MULTI_SEGMENT_TRANSCRIPT_CATEGORIES:
        return True
    if seg_count > 1 and bool((ann.source_track or "").strip()) and not ann.is_primer:
        return True
    return False


def resolve_spliced_segments(
    ann: SequenceAnnotation,
    seq_len: int,
    intron_anns: Sequence[tuple[str | None, list[tuple[int, int]]]],
    single_exon_anns: Sequence[tuple[str | None, list[tuple[int, int]]]],
) -> list[tuple[int, int]]:
    """Resolve exon-only 1-based segments for a transcript/CDS annotation (splicing out introns)."""
    segs = _merge_intervals(ann.resolved_segments(max_len=seq_len))
    if not segs:
        return []
    # Multi-segment annotations (GenBank join(...), UCSC/Ensembl exon blocks, SnapGene multi-segment)
    # already encode their exact exon intervals; gaps between segments are the introns.
    if len(segs) >= 2:
        return segs

    # Single-span CDS/mRNA annotation: check for explicit Intron annotations inside it,
    # or separated single-segment Exon annotations with intervening intronic gaps.
    s0, e0 = segs[0]
    compat_introns: list[tuple[int, int]] = []
    for i_strand, i_segs in intron_anns:
        if not _strands_compatible(ann.strand, i_strand):
            continue
        for is_, ie_ in i_segs:
            if ie_ < s0 or is_ > e0:
                continue
            if is_ <= s0 and ie_ >= e0:
                continue
            compat_introns.append((is_, ie_))

    if compat_introns:
        spliced = _subtract_intervals(segs, compat_introns)
        if spliced:
            return spliced

    compat_exons: list[tuple[int, int]] = []
    for e_strand, e_segs in single_exon_anns:
        if not _strands_compatible(ann.strand, e_strand):
            continue
        for es, ee in e_segs:
            if ee < s0 or es > e0:
                continue
            compat_exons.append((es, ee))

    if compat_exons:
        intersected = _intersect_intervals(segs, compat_exons)
        disjoint = _merge_intervals(intersected, merge_adjacent=True)
        if len(disjoint) >= 2:
            return disjoint

    return segs


def _annotation_isoform_base_name(ann: SequenceAnnotation, genomic_name: str, idx: int) -> str:
    base = (ann.name or ann.label or f"{genomic_name}_isoform_{idx}").strip()
    quals = getattr(ann, "qualifiers", None) or {}
    for qkey in ("transcript_id", "protein_id"):
        vals = quals.get(qkey)
        if vals and vals[0]:
            tid = str(vals[0]).strip()
            if tid and tid not in base:
                return f"{base} ({tid})"
    return base


def extract_spliced_isoforms(genomic_record: SequenceRecord) -> list[SequenceRecord]:
    """Build spliced mRNA/transcript records per CDS/mRNA/multi-exon annotation.

    Splices out introns for each annotation individually:
    * Multi-segment `mRNA`, `transcript`, `CDS`, `ORF`, `ncRNA`, and UCSC/Ensembl
      multi-segment `Exon` annotations concatenate their exon segments (`join(...)`).
    * Single-span `CDS` / `mRNA` / `transcript` annotations subtract overlapping
      `Intron` annotations (or intersect with gapped `Exon` annotations) on the
      same strand when present.
    """
    raw_seq = _clean_dna(genomic_record.ungapped_sequence_str)
    n = len(raw_seq)
    if n == 0:
        return []

    intron_anns: list[tuple[str | None, list[tuple[int, int]]]] = []
    single_exon_anns: list[tuple[str | None, list[tuple[int, int]]]] = []
    for ann in genomic_record.annotations:
        cat = (ann.category or "").strip().lower()
        segs = ann.resolved_segments(max_len=n)
        if not segs:
            continue
        if cat == "intron":
            intron_anns.append((ann.strand, segs))
        elif cat == "exon" and len(segs) == 1:
            single_exon_anns.append((ann.strand, segs))

    staged: list[tuple[str, str, str, int]] = []
    for idx, ann in enumerate(genomic_record.annotations, start=1):
        raw_segs = ann.resolved_segments(max_len=n)
        if not raw_segs:
            continue
        if not is_transcript_annotation(ann, len(raw_segs)):
            continue
        segs = resolve_spliced_segments(ann, n, intron_anns, single_exon_anns)
        if not segs:
            continue
        spliced = "".join(raw_seq[s - 1 : e] for s, e in segs if 1 <= s <= e <= n)
        if not spliced:
            continue
        if ann.strand == "-":
            spliced = _revcomp(spliced)

        base_name = _annotation_isoform_base_name(ann, genomic_record.name, idx)
        cat_label = (ann.category or "transcript").strip() or "transcript"
        staged.append((base_name, cat_label, spliced, len(segs)))

    name_counts: dict[str, int] = {}
    name_cat_counts: dict[tuple[str, str], int] = {}
    for base_name, cat_label, _seq, _nex in staged:
        name_counts[base_name] = name_counts.get(base_name, 0) + 1
        name_cat_counts[(base_name, cat_label)] = name_cat_counts.get((base_name, cat_label), 0) + 1

    name_cat_seen: dict[tuple[str, str], int] = {}
    isoforms: list[SequenceRecord] = []
    seen_sigs: set[tuple[str, str]] = set()

    for base_name, cat_label, spliced, n_exons in staged:
        if name_counts[base_name] == 1:
            iso_name = base_name
        else:
            key = (base_name, cat_label)
            name_cat_seen[key] = name_cat_seen.get(key, 0) + 1
            if name_cat_counts[key] == 1:
                iso_name = f"{base_name} [{cat_label}]"
            else:
                iso_name = f"{base_name} [{cat_label} #{name_cat_seen[key]}]"

        sig = (iso_name, spliced)
        if sig in seen_sigs:
            continue
        seen_sigs.add(sig)

        isoforms.append(
            SequenceRecord.from_str(
                iso_name,
                spliced,
                description=(
                    f"Spliced {cat_label} from {genomic_record.name} "
                    f"({n_exons} exon{'s' if n_exons != 1 else ''}, {len(spliced)} bp)"
                ),
                topology="linear",
                molecule_type="DNA",
            )
        )

    return isoforms
