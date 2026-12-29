"""Pure-Python genomic transcript & intron splicing utilities.

Shared across Virtual PCR (RT-PCR / spliced-exon workflows), future Cloning
reading-frame checks (Plan 002), and standalone transcript extraction tools.
Kept free of Qt dependencies per ADR-001.
"""

from __future__ import annotations

from dataclasses import dataclass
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


@dataclass(frozen=True)
class SplicedTranscriptSpec:
    """Structured descriptor for an annotated spliced transcript in 5'->3' sense orientation."""

    name: str
    transcript_id: str
    category: str
    strand: str  # "+", "-", or "*"
    genomic_exons: tuple[tuple[int, int], ...]  # Ordered 5'->3' along direction of transcription
    sequence: str  # Sense-oriented spliced DNA sequence
    record: SequenceRecord

    @property
    def exon_count(self) -> int:
        return len(self.genomic_exons)

    @property
    def length(self) -> int:
        return len(self.sequence)


def _annotation_transcript_id(ann: SequenceAnnotation, fallback_name: str) -> str:
    quals = getattr(ann, "qualifiers", None) or {}
    for qkey in ("transcript_id", "protein_id", "locus_tag", "gene"):
        vals = quals.get(qkey)
        if vals and vals[0]:
            tid = str(vals[0]).strip()
            if tid:
                return tid
    return fallback_name


def list_spliced_transcripts(genomic_record: SequenceRecord) -> list[SplicedTranscriptSpec]:
    """Extract structured spliced transcript specs (all in 5'->3' sense orientation).

    Splices out introns for each CDS / mRNA / transcript / multi-exon annotation individually:
    * Multi-segment `mRNA`, `transcript`, `CDS`, `ORF`, `ncRNA`, and UCSC/Ensembl
      multi-segment `Exon` annotations concatenate their exon segments (`join(...)`).
    * Single-span `CDS` / `mRNA` / `transcript` annotations subtract overlapping
      `Intron` annotations (or intersect with gapped `Exon` annotations) on the
      same strand when present.
    * Minus-strand (`-`) annotations are ordered 5'->3' (descending genomic coordinates)
      and reverse-complemented so every transcript and its exon annotations are in sense orientation.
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

    staged: list[tuple[str, str, str, str, list[tuple[int, int]], str]] = []
    for idx, ann in enumerate(genomic_record.annotations, start=1):
        raw_segs = ann.resolved_segments(max_len=n)
        if not raw_segs:
            continue
        if not is_transcript_annotation(ann, len(raw_segs)):
            continue
        segs = resolve_spliced_segments(ann, n, intron_anns, single_exon_anns)
        valid_segs = [(s, e) for s, e in segs if 1 <= s <= e <= n]
        if not valid_segs:
            continue

        is_minus = ann.strand == "-"
        ordered_exons = list(reversed(valid_segs)) if is_minus else list(valid_segs)
        exon_seqs = [
            _revcomp(raw_seq[s - 1 : e]) if is_minus else raw_seq[s - 1 : e]
            for s, e in ordered_exons
        ]
        spliced = "".join(exon_seqs)
        if not spliced:
            continue

        base_name = _annotation_isoform_base_name(ann, genomic_record.name, idx)
        tid = _annotation_transcript_id(ann, base_name)
        cat_label = (ann.category or "transcript").strip() or "transcript"
        strand_label = ann.strand if ann.strand in ("+", "-") else "+"
        staged.append((base_name, tid, cat_label, strand_label, ordered_exons, spliced))

    name_counts: dict[str, int] = {}
    name_cat_counts: dict[tuple[str, str], int] = {}
    for base_name, _tid, cat_label, _strand, _exons, _seq in staged:
        name_counts[base_name] = name_counts.get(base_name, 0) + 1
        name_cat_counts[(base_name, cat_label)] = name_cat_counts.get((base_name, cat_label), 0) + 1

    name_cat_seen: dict[tuple[str, str], int] = {}
    specs: list[SplicedTranscriptSpec] = []
    seen_sigs: set[tuple[str, str]] = set()

    for base_name, tid, cat_label, strand_label, ordered_exons, spliced in staged:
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

        n_exons = len(ordered_exons)
        exon_anns: list[SequenceAnnotation] = []
        cursor = 1
        for ex_idx, (gs, ge) in enumerate(ordered_exons, start=1):
            ex_len = ge - gs + 1
            ex_end = cursor + ex_len - 1
            exon_anns.append(
                SequenceAnnotation(
                    label=f"Exon {ex_idx}",
                    name=f"{tid} Exon {ex_idx}",
                    start=cursor,
                    end=ex_end,
                    category="Exon",
                    color="#00838f",
                    strand="+",
                    segments=[(cursor, ex_end)],
                    notes=(
                        f"Exon {ex_idx}/{n_exons} of {tid} "
                        f"(genomic {gs}..{ge}, strand {strand_label}; sense orientation)"
                    ),
                    qualifiers={
                        "transcript_id": [tid],
                        "exon_number": [str(ex_idx)],
                        "genomic_location": [f"{gs}..{ge}"],
                        "genomic_strand": [strand_label],
                    },
                )
            )
            cursor = ex_end + 1

        rec = SequenceRecord.from_str(
            iso_name,
            spliced,
            description=(
                f"Spliced {cat_label} from {genomic_record.name} "
                f"({n_exons} exon{'s' if n_exons != 1 else ''}, strand {strand_label} -> sense, {len(spliced)} bp)"
            ),
            annotations=exon_anns,
            topology="linear",
            molecule_type="DNA",
        )
        specs.append(
            SplicedTranscriptSpec(
                name=iso_name,
                transcript_id=tid,
                category=cat_label,
                strand=strand_label,
                genomic_exons=tuple(ordered_exons),
                sequence=spliced,
                record=rec,
            )
        )

    return specs


def extract_spliced_isoforms(
    genomic_record: SequenceRecord,
    *,
    selected_indices: Sequence[int] | None = None,
) -> list[SequenceRecord]:
    """Build spliced sense-oriented transcript records per CDS/mRNA/multi-exon annotation."""
    specs = list_spliced_transcripts(genomic_record)
    if selected_indices is not None:
        keep = {int(i) for i in selected_indices}
        specs = [sp for idx, sp in enumerate(specs) if idx in keep]
    return [sp.record.clone() for sp in specs]


def extract_transcript_exons(
    genomic_record: SequenceRecord,
    *,
    selected_indices: Sequence[int] | None = None,
) -> list[SequenceRecord]:
    """Extract individual exons from annotated transcripts in 5'->3' sense orientation.

    Each returned `SequenceRecord` represents a single exon ordered 5'->3' along
    transcription (reversed and reverse-complemented for `-`-strand transcripts)
    and carries a full-length `Exon` annotation recording `transcript_id`,
    `exon_number`, and original genomic coordinates/strand.
    """
    raw_seq = _clean_dna(genomic_record.ungapped_sequence_str)
    n = len(raw_seq)
    if n == 0:
        return []

    specs = list_spliced_transcripts(genomic_record)
    if selected_indices is not None:
        keep = {int(i) for i in selected_indices}
        specs = [sp for idx, sp in enumerate(specs) if idx in keep]

    exon_records: list[SequenceRecord] = []
    for sp in specs:
        is_minus = sp.strand == "-"
        total_exons = sp.exon_count
        tid = sp.transcript_id
        for ex_idx, (gs, ge) in enumerate(sp.genomic_exons, start=1):
            ex_seq = _revcomp(raw_seq[gs - 1 : ge]) if is_minus else raw_seq[gs - 1 : ge]
            if not ex_seq:
                continue
            ex_len = len(ex_seq)
            rec_name = f"{tid}_Exon{ex_idx}"
            ann = SequenceAnnotation(
                label=f"Exon {ex_idx}",
                name=f"{tid} Exon {ex_idx}",
                start=1,
                end=ex_len,
                category="Exon",
                color="#00838f",
                strand="+",
                segments=[(1, ex_len)],
                notes=(
                    f"Exon {ex_idx}/{total_exons} of {tid} ({sp.category}) "
                    f"from {genomic_record.name}:{gs}..{ge} ({sp.strand} strand -> sense)"
                ),
                qualifiers={
                    "transcript_id": [tid],
                    "exon_number": [str(ex_idx)],
                    "total_exons": [str(total_exons)],
                    "genomic_location": [f"{gs}..{ge}"],
                    "genomic_strand": [sp.strand],
                },
            )
            exon_records.append(
                SequenceRecord.from_str(
                    rec_name,
                    ex_seq,
                    description=(
                        f"Exon {ex_idx}/{total_exons} of {tid} ({sp.category}, "
                        f"genomic {gs}..{ge} {sp.strand} -> sense, {ex_len} bp)"
                    ),
                    annotations=[ann],
                    topology="linear",
                    molecule_type="DNA",
                )
            )

    return exon_records
