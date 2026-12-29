"""Pure-Python site-specific recombination engine (Cre / Flp / Dre / VCre).

Implements Plan 003 with zero Qt dependencies (ADR-001):
* Built-in orientation-aware site motif library for Cre (lox), Flp (FRT),
  Dre (rox), and VCre (Vlox), including heterospecific spacer mutants and
  arm-mutant lox66 / lox71 -> lox72 scars.
* Exact and mismatch-tolerant (arm-only, strict spacer) site scanning with
  circular origin wrap-around support.
* Annotation auditing & one-click repair comparing existing 'Recombination Site'
  (or site-named) annotations against sequence motifs.
* Exact strand-exchange mechanics (excision with optional circular episome,
  inversion, multi-step FLEx/DIO & 3-loxP cascades, ordered multi-recombinase
  pipelines, and mixed-site combination comparisons).
* Biology-aware annotation propagation (multi-segment mRNA/CDS exon removal &
  coordinate shifting, boundary clipping, inversion mirroring + strand flip,
  and retained scar annotation).
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field
from itertools import combinations, permutations
import re
from typing import Literal, Sequence

from ..constants import COMPLEMENT_MAP
from .sequence import SequenceAnnotation, SequenceRecord

RecombinaseName = Literal["Cre", "Flp", "Dre", "VCre"]
RECOMBINASE_ORDER: tuple[RecombinaseName, ...] = ("Cre", "Flp", "Dre", "VCre")

LOX72_REVERSAL_NOTE = (
    "Note: lox72 double-mutant scars are treated as effectively irreversible in "
    "automated cascades, but high levels of Cre and prolonged Cre expression "
    "may still result in reversal."
)

_RECOMB_ANNOTATION_NAME_RE = re.compile(
    r"\b(?:lox(?:p|2272|511|5171|66|71|72|m\d*|n)?|frt(?:48|34|3|5)?|f3|f5|rox(?:p|2|12)?|vlox(?:p|2272|m\d*)?)\b",
    re.IGNORECASE,
)
_NON_RECOMB_ANNOTATION_NAME_RE = re.compile(
    r"\b(?:primer|oligo|probe|gRNA|sgRNA|amplicon|genotyp\w*)\b",
    re.IGNORECASE,
)
_NON_RECOMB_CATEGORIES = frozenset(
    {
        "primer site",
        "primer_bind",
        "primer",
        "cds",
        "exon",
        "intron",
        "mrna",
        "gene",
        "promoter",
        "terminator",
        "origin",
        "resistance",
        "polya",
        "poly_a",
        "utr",
        "5'utr",
        "3'utr",
    }
)
_RECOMB_SITE_COLOR = "#ef6c00"
_DNA_BASES = frozenset("ACGTN")


def _clean_dna(raw: str) -> str:
    out: list[str] = []
    for ch in str(raw or "").upper():
        if ch == "U":
            ch = "T"
        if ch in "ACGTRYKMSWBDHVN":
            out.append(ch)
    return "".join(out)


def _revcomp(seq: str) -> str:
    return _clean_dna(seq).translate(COMPLEMENT_MAP)[::-1]


@dataclass(frozen=True)
class SiteMotif:
    """Canonical site-specific recombination target motif on the '+' strand."""

    name: str
    recombinase: RecombinaseName
    left_arm: str
    spacer: str
    right_arm: str
    compat_group: str
    is_low_activity: bool = False
    aliases: tuple[str, ...] = ()

    @property
    def sequence(self) -> str:
        return self.left_arm + self.spacer + self.right_arm

    @property
    def length(self) -> int:
        return len(self.left_arm) + len(self.spacer) + len(self.right_arm)

    @property
    def spacer_offset(self) -> int:
        return len(self.left_arm)

    @property
    def spacer_length(self) -> int:
        return len(self.spacer)


# Ordered longest-first within each family so FRT-48 matches before embedded 34-bp FRT.
BUILTIN_SITE_MOTIFS: tuple[SiteMotif, ...] = (
    # ---- Cre (lox family: 13-8-13 = 34 bp; all spacers aligned to canonical loxP GCATACAT '+' strand) ----
    SiteMotif("loxP", "Cre", "ATAACTTCGTATA", "GCATACAT", "TATACGAAGTTAT", "loxP"),
    SiteMotif("lox2272", "Cre", "ATAACTTCGTATA", "GGATACTT", "TATACGAAGTTAT", "lox2272"),
    SiteMotif("lox511", "Cre", "ATAACTTCGTATA", "GTATACAT", "TATACGAAGTTAT", "lox511"),
    SiteMotif("lox5171", "Cre", "ATAACTTCGTATA", "GTACACAT", "TATACGAAGTTAT", "lox5171"),
    SiteMotif("lox71", "Cre", "TACCGTTCGTATA", "GCATACAT", "TATACGAAGTTAT", "loxP"),
    SiteMotif("lox66", "Cre", "ATAACTTCGTATA", "GCATACAT", "TATACGAACGGTA", "loxP"),
    SiteMotif(
        "lox72",
        "Cre",
        "TACCGTTCGTATA",
        "GCATACAT",
        "TATACGAACGGTA",
        "loxP",
        is_low_activity=True,
        aliases=("lox71/66", "lox71-66", "lox66/71"),
    ),
    # ---- Flp (FRT family: 48 bp full & 34 bp minimal 13-8-13) ----
    SiteMotif(
        "FRT-48",
        "Flp",
        "GAAGTTCCTATTCCGAAGTTCCTATTC",
        "TCTAGAAA",
        "GTATAGGAACTTC",
        "FRT",
        aliases=("FRT48", "FRT"),
    ),
    SiteMotif("FRT", "Flp", "GAAGTTCCTATTC", "TCTAGAAA", "GTATAGGAACTTC", "FRT", aliases=("FRT34",)),
    SiteMotif("F3", "Flp", "GAAGTTCCTATTC", "TTCAAATA", "GTATAGGAACTTC", "F3", aliases=("FRT-F3", "FRT3")),
    SiteMotif("F5", "Flp", "GAAGTTCCTATTC", "TTCAAAAG", "GTATAGGAACTTC", "F5", aliases=("FRT-F5", "FRT5")),
    # ---- Dre (rox family: 12-8-12 = 32 bp) ----
    SiteMotif("roxP", "Dre", "TAACTTTAAATA", "ATGCCAAT", "TATTTAAAGTTA", "roxP", aliases=("rox",)),
    SiteMotif("rox12", "Dre", "TAACTTTAAATA", "AGGCCTGT", "TATTTAAAGTTA", "rox12"),
    # ---- VCre (Vlox family: 13-8-13 = 34 bp) ----
    SiteMotif("VloxP", "VCre", "TCAATTTCTGAGA", "ACTGTCAT", "TCTCGGAAATTGA", "VloxP"),
    SiteMotif("Vlox2272", "VCre", "TCAATTTCTGAGA", "AGTGTCTT", "TCTCGGAAATTGA", "Vlox2272"),
)

MOTIFS_BY_NAME: dict[str, SiteMotif] = {m.name: m for m in BUILTIN_SITE_MOTIFS}


@dataclass(frozen=True)
class DetectedSite:
    """An orientation-aware recombination site detected on a DNA sequence."""

    site_id: str
    motif_name: str
    recombinase: RecombinaseName
    compat_group: str
    strand: Literal["+", "-"]
    start: int                  # 1-based inclusive start on template
    end: int                    # 1-based inclusive end on template (may be < start if wraps_origin)
    spacer_start: int           # 1-based inclusive start of asymmetric core spacer
    spacer_end: int             # 1-based inclusive end of asymmetric core spacer
    sequence: str               # Top-strand sequence spanning start..end
    mismatches: int = 0
    is_low_activity: bool = False
    wraps_origin: bool = False

    @property
    def length(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True)
class SiteAuditIssue:
    """Inconsistency detected between an existing annotation and sequence-verified sites."""

    severity: Literal["error", "warning", "info"]
    kind: Literal[
        "strand_mismatch",
        "coord_mismatch",
        "variant_mismatch",
        "mutated_or_unrecognized",
        "unannotated_site",
    ]
    message: str
    annotation_index: int | None = None
    detected_site: DetectedSite | None = None


@dataclass
class RecombinationProduct:
    """Predicted recombined DNA construct with propagated annotations and lineage."""

    name: str
    record: SequenceRecord
    recombinase_path: tuple[str, ...]
    event_type: str             # "Excision", "Inversion", "FLEx / DIO", "Sequence", "Episome"
    steps: list[str] = field(default_factory=list)
    is_terminal: bool = True
    is_episome: bool = False
    delta_bp: int = 0
    warnings: list[str] = field(default_factory=list)


def _extract_circular_window(seq: str, start_0: int, length: int) -> str:
    n = len(seq)
    if n == 0 or length <= 0:
        return ""
    idx = start_0 % n
    if idx + length <= n:
        return seq[idx : idx + length]
    first = seq[idx:]
    rem = length - len(first)
    return first + seq[:rem]


def _match_motif_on_window(
    window: str,
    motif: SiteMotif,
    strand: Literal["+", "-"],
    max_arm_mismatches: int,
) -> int | None:
    """Return arm mismatch count if `window` matches `motif` on `strand` (strict spacer)."""
    if len(window) != motif.length:
        return None
    target = motif.sequence if strand == "+" else _revcomp(motif.sequence)
    if strand == "+":
        sp_s = motif.spacer_offset
        sp_e = sp_s + motif.spacer_length
    else:
        sp_s = len(motif.right_arm)
        sp_e = sp_s + motif.spacer_length

    # Core asymmetric spacer must match strictly so heterospecific sites never cross-match
    if window[sp_s:sp_e] != target[sp_s:sp_e]:
        return None

    mm = 0
    for i in range(sp_s):
        if window[i] != target[i]:
            mm += 1
            if mm > max_arm_mismatches:
                return None
    for i in range(sp_e, motif.length):
        if window[i] != target[i]:
            mm += 1
            if mm > max_arm_mismatches:
                return None
    return mm


def _occupied_positions(start_1: int, length: int, seq_len: int, circular: bool) -> set[int]:
    if not circular:
        return set(range(start_1, start_1 + length))
    return {((start_1 - 1 + offset) % seq_len) + 1 for offset in range(length)}


def find_recombination_sites(
    record: SequenceRecord,
    *,
    recombinases: Sequence[str] | None = None,
    max_arm_mismatches: int = 0,
) -> list[DetectedSite]:
    """Scan `record` (both strands, circular-aware) for canonical Cre/Flp/Dre/VCre sites."""
    seq = _clean_dna(record.ungapped_sequence_str)
    n = len(seq)
    if n == 0:
        return []

    circular = bool(record.is_circular)
    allowed_recomb = (
        {r.strip().lower() for r in recombinases if str(r).strip()}
        if recombinases is not None
        else None
    )
    motifs = [
        m
        for m in BUILTIN_SITE_MOTIFS
        if allowed_recomb is None or m.recombinase.lower() in allowed_recomb
    ]
    if not motifs:
        return []

    max_mm = max(0, int(max_arm_mismatches))
    candidates: list[tuple[int, int, int, SiteMotif, Literal["+", "-"], str]] = []

    for motif in motifs:
        mlen = motif.length
        if mlen > n:
            continue
        limit = n if circular else (n - mlen + 1)
        haystack = (seq + seq[: mlen - 1]) if circular else seq
        fwd_seq = motif.sequence
        rev_seq = _revcomp(fwd_seq)

        for strand, target in (("+", fwd_seq), ("-", rev_seq)):
            if max_mm == 0:
                idx = haystack.find(target, 0)
                while idx != -1 and idx < limit:
                    candidates.append((0, -mlen, idx, motif, strand, target))  # type: ignore[arg-type]
                    idx = haystack.find(target, idx + 1)
            else:
                sp_s = motif.spacer_offset if strand == "+" else len(motif.right_arm)
                sp_e = sp_s + motif.spacer_length
                spacer = target[sp_s:sp_e]
                sp_idx = haystack.find(spacer, sp_s)
                while sp_idx != -1:
                    pos0 = sp_idx - sp_s
                    if pos0 >= limit:
                        break
                    win = haystack[pos0 : pos0 + mlen]
                    mm = 0
                    for i in range(sp_s):
                        if win[i] != target[i]:
                            mm += 1
                            if mm > max_mm:
                                break
                    if mm <= max_mm:
                        for i in range(sp_e, mlen):
                            if win[i] != target[i]:
                                mm += 1
                                if mm > max_mm:
                                    break
                    if mm <= max_mm:
                        candidates.append((mm, -mlen, pos0, motif, strand, win))  # type: ignore[arg-type]
                    sp_idx = haystack.find(spacer, sp_idx + 1)

    candidates.sort(key=lambda c: (c[0], c[1], c[2]))

    occupied: set[int] = set()
    raw_hits: list[tuple[int, SiteMotif, Literal["+", "-"], int, str]] = []
    for mm, _neg_len, pos0, motif, strand, win in candidates:
        start_1 = pos0 + 1
        span_set = _occupied_positions(start_1, motif.length, n, circular)
        if span_set & occupied:
            continue
        occupied |= span_set
        raw_hits.append((start_1, motif, strand, mm, win))

    raw_hits.sort(key=lambda h: h[0])

    counts_by_name: dict[str, int] = {}
    detected: list[DetectedSite] = []
    for start_1, motif, strand, mm, win in raw_hits:
        counts_by_name[motif.name] = counts_by_name.get(motif.name, 0) + 1
        site_id = f"{motif.name}_{counts_by_name[motif.name]}"

        end_1 = ((start_1 - 1 + motif.length - 1) % n) + 1 if circular else (start_1 + motif.length - 1)
        wraps = circular and (start_1 + motif.length - 1 > n)

        sp_rel = motif.spacer_offset if strand == "+" else len(motif.right_arm)
        sp_s1 = ((start_1 - 1 + sp_rel) % n) + 1 if circular else (start_1 + sp_rel)
        sp_e1 = (
            ((start_1 - 1 + sp_rel + motif.spacer_length - 1) % n) + 1
            if circular
            else (start_1 + sp_rel + motif.spacer_length - 1)
        )

        detected.append(
            DetectedSite(
                site_id=site_id,
                motif_name=motif.name,
                recombinase=motif.recombinase,
                compat_group=motif.compat_group,
                strand=strand,
                start=start_1,
                end=end_1,
                spacer_start=sp_s1,
                spacer_end=sp_e1,
                sequence=win,
                mismatches=mm,
                is_low_activity=motif.is_low_activity,
                wraps_origin=wraps,
            )
        )

    return detected


def _is_recomb_annotation(ann: SequenceAnnotation) -> bool:
    cat = (ann.category or "").strip().lower()
    if cat in ("recombination site", "misc_recomb", "recombination"):
        return True
    if cat in _NON_RECOMB_CATEGORIES:
        return False
    combined = f"{ann.name or ''} {ann.label or ''}"
    if _NON_RECOMB_ANNOTATION_NAME_RE.search(combined):
        return False
    if _RECOMB_ANNOTATION_NAME_RE.search(combined):
        return True
    return False


def _canonical_name_matches_motif(text: str, motif: SiteMotif) -> bool:
    low = (text or "").strip().lower()
    if not low:
        return True
    valid_tokens = {motif.name.lower()} | {a.lower() for a in motif.aliases}
    # If text mentions a specific known motif name, check whether it matches this motif
    found = [m.group(0).lower() for m in _RECOMB_ANNOTATION_NAME_RE.finditer(low)]
    if not found:
        return True
    return any(tok in valid_tokens for tok in found)


def audit_recombination_annotations(
    record: SequenceRecord,
    *,
    max_arm_mismatches: int = 0,
) -> tuple[list[DetectedSite], list[SiteAuditIssue]]:
    """Compare existing recombination-site annotations against DNA motifs and flag inconsistencies."""
    detected = find_recombination_sites(record, max_arm_mismatches=max_arm_mismatches)
    n = len(_clean_dna(record.ungapped_sequence_str))
    circular = bool(record.is_circular)
    issues: list[SiteAuditIssue] = []

    matched_site_ids: set[str] = set()
    site_pos_sets = {
        s.site_id: _occupied_positions(s.start, s.length, n, circular)
        for s in detected
    }

    for idx, ann in enumerate(record.annotations):
        if not _is_recomb_annotation(ann):
            continue
        segs = ann.resolved_segments(max_len=n)
        if not segs:
            continue
        ann_positions: set[int] = set()
        for s, e in segs:
            ann_positions.update(range(s, e + 1))

        # Find best overlapping detected site
        best_site: DetectedSite | None = None
        best_overlap = 0
        for site in detected:
            ov = len(ann_positions & site_pos_sets[site.site_id])
            if ov > best_overlap:
                best_overlap = ov
                best_site = site

        ann_display = ann.name or ann.label or f"Annotation #{idx + 1}"
        if best_site is None or best_overlap < 10:
            issues.append(
                SiteAuditIssue(
                    severity="error",
                    kind="mutated_or_unrecognized",
                    message=(
                        f"Annotated site '{ann_display}' ({ann.start}..{ann.end}) does not match "
                        f"any canonical Cre/Flp/Dre/VCre motif (possible spacer/arm mutation or wrong span)."
                    ),
                    annotation_index=idx,
                    detected_site=None,
                )
            )
            continue

        matched_site_ids.add(best_site.site_id)
        motif = MOTIFS_BY_NAME[best_site.motif_name]

        if ann.strand != best_site.strand:
            issues.append(
                SiteAuditIssue(
                    severity="error",
                    kind="strand_mismatch",
                    message=(
                        f"Annotated site '{ann_display}' ({ann.start}..{ann.end}) has strand "
                        f"'{ann.strand or '*'}', but the actual {best_site.motif_name} spacer "
                        f"orientation is '{best_site.strand}'."
                    ),
                    annotation_index=idx,
                    detected_site=best_site,
                )
            )

        if ann_positions != site_pos_sets[best_site.site_id]:
            issues.append(
                SiteAuditIssue(
                    severity="warning",
                    kind="coord_mismatch",
                    message=(
                        f"Annotated site '{ann_display}' spans {ann.start}..{ann.end}, "
                        f"but exact {best_site.motif_name} coordinates are "
                        f"{best_site.start}..{best_site.end}."
                    ),
                    annotation_index=idx,
                    detected_site=best_site,
                )
            )

        if not _canonical_name_matches_motif(f"{ann.name} {ann.label}", motif):
            issues.append(
                SiteAuditIssue(
                    severity="warning",
                    kind="variant_mismatch",
                    message=(
                        f"Annotated site '{ann_display}' ({best_site.start}..{best_site.end}) "
                        f"is actually '{best_site.motif_name}' ({best_site.recombinase})."
                    ),
                    annotation_index=idx,
                    detected_site=best_site,
                )
            )

    for site in detected:
        if site.site_id not in matched_site_ids:
            issues.append(
                SiteAuditIssue(
                    severity="info",
                    kind="unannotated_site",
                    message=(
                        f"Detected unannotated {site.motif_name} ({site.recombinase}, "
                        f"strand '{site.strand}') at {site.start}..{site.end}."
                    ),
                    annotation_index=None,
                    detected_site=site,
                )
            )

    return detected, issues


def _site_to_annotation(site: DetectedSite, *, note_override: str = "") -> SequenceAnnotation:
    note = note_override or (
        f"{site.recombinase} recombination site ({site.motif_name}"
        + (f", {site.mismatches} arm mismatch(es)" if site.mismatches else "")
        + ")"
    )
    if site.motif_name == "lox72":
        note = f"{note} | {LOX72_REVERSAL_NOTE}"
    return SequenceAnnotation(
        label=site.motif_name[:12],
        name=site.motif_name,
        start=site.start,
        end=site.end,
        category="Recombination Site",
        color=_RECOMB_SITE_COLOR,
        strand=site.strand,
        segments=[(site.start, site.end)],
        wrap_around=site.wraps_origin,
        notes=note,
    )


def build_corrected_site_annotations(
    record: SequenceRecord,
    *,
    max_arm_mismatches: int = 0,
) -> list[SequenceAnnotation]:
    """Return a cleaned annotation list fixing strand/coord/variant errors and adding detected sites."""
    detected, issues = audit_recombination_annotations(record, max_arm_mismatches=max_arm_mismatches)
    n = len(_clean_dna(record.ungapped_sequence_str))
    circular = bool(record.is_circular)
    site_pos_sets = {
        s.site_id: _occupied_positions(s.start, s.length, n, circular)
        for s in detected
    }

    # Map annotation index -> detected site that matched it
    ann_to_site: dict[int, DetectedSite] = {}
    for issue in issues:
        if issue.annotation_index is not None and issue.detected_site is not None:
            ann_to_site[issue.annotation_index] = issue.detected_site

    # Also match clean existing recombination annotations so we don't duplicate them
    matched_sites: set[str] = set()
    updated: list[SequenceAnnotation] = []
    for idx, ann in enumerate(record.annotations):
        if idx in ann_to_site:
            site = ann_to_site[idx]
            matched_sites.add(site.site_id)
            fixed = _site_to_annotation(site)
            if ann.notes and site.motif_name not in ann.notes:
                fixed.notes = f"{fixed.notes}; {ann.notes}"
            updated.append(fixed)
            continue

        if _is_recomb_annotation(ann):
            segs = ann.resolved_segments(max_len=n)
            ann_pos = {p for s, e in segs for p in range(s, e + 1)}
            for site in detected:
                if len(ann_pos & site_pos_sets[site.site_id]) >= 10:
                    matched_sites.add(site.site_id)
                    break
        updated.append(ann.clone())

    for site in detected:
        if site.site_id not in matched_sites:
            updated.append(_site_to_annotation(site))

    return updated


def are_sites_compatible(
    site_a: DetectedSite,
    site_b: DetectedSite,
    *,
    allow_low_activity: bool = False,
) -> bool:
    """Return True if two sites can recombine under the same recombinase."""
    if site_a.site_id == site_b.site_id:
        return False
    if site_a.recombinase != site_b.recombinase:
        return False
    if site_a.compat_group != site_b.compat_group:
        return False
    if not allow_low_activity and (site_a.is_low_activity or site_b.is_low_activity):
        return False
    return True


def _identify_motif_exact(seq: str, strand: Literal["+", "-"], recombinase: RecombinaseName) -> SiteMotif | None:
    for motif in BUILTIN_SITE_MOTIFS:
        if motif.recombinase != recombinase:
            continue
        if _match_motif_on_window(seq, motif, strand, max_arm_mismatches=0) == 0:
            return motif
    for motif in BUILTIN_SITE_MOTIFS:
        if motif.recombinase != recombinase:
            continue
        if _match_motif_on_window(seq, motif, strand, max_arm_mismatches=2) is not None:
            return motif
    return None


def _rotate_record_1based(record: SequenceRecord, new_origin_1based: int) -> SequenceRecord:
    """Rotate a circular SequenceRecord so 1-based `new_origin_1based` becomes position 1."""
    seq = _clean_dna(record.ungapped_sequence_str)
    n = len(seq)
    shift = (new_origin_1based - 1) % n
    if shift == 0:
        return record.clone()

    rot_seq = seq[shift:] + seq[:shift]

    def _map_pos(p: int) -> int:
        return ((p - 1 - shift) % n) + 1

    new_anns: list[SequenceAnnotation] = []
    for ann in record.annotations:
        segs = ann.resolved_segments(max_len=n)
        if not segs:
            continue
        mapped_segs: list[tuple[int, int]] = []
        wraps = False
        for s, e in segs:
            ns, ne = _map_pos(s), _map_pos(e)
            if ns > ne:
                wraps = True
            mapped_segs.append((ns, ne))
        cloned = ann.clone()
        cloned.segments = mapped_segs
        cloned.start = mapped_segs[0][0]
        cloned.end = mapped_segs[-1][1]
        cloned.wrap_around = wraps
        new_anns.append(cloned)

    return SequenceRecord.from_str(
        record.name,
        rot_seq,
        description=record.description,
        annotations=new_anns,
        topology=record.topology,
        molecule_type=record.molecule_type,
        strandedness=record.strandedness,
        methylation=set(record.methylation),
    )


def _propagate_annotations_excision(
    annotations: Sequence[SequenceAnnotation],
    seq_len: int,
    exc_start: int,
    exc_end: int,
    site_a: DetectedSite,
    site_b: DetectedSite,
    recombinase: str,
) -> tuple[list[SequenceAnnotation], list[SequenceAnnotation]]:
    """Propagate annotations across excision `[exc_start..exc_end]` into (main_anns, episome_anns)."""
    exc_len = exc_end - exc_start + 1
    main_anns: list[SequenceAnnotation] = []
    epi_anns: list[SequenceAnnotation] = []

    site_a_range = range(site_a.start, site_a.end + 1)
    site_b_range = range(site_b.start, site_b.end + 1)

    for ann in annotations:
        segs = ann.resolved_segments(max_len=seq_len)
        if not segs:
            continue

        # Skip old recombination annotations belonging to the two reacting sites (replaced by scar)
        if _is_recomb_annotation(ann):
            ann_pos = {p for s, e in segs for p in range(s, e + 1)}
            if len(ann_pos & set(site_a_range)) >= 10 or len(ann_pos & set(site_b_range)) >= 10:
                continue

        kept_main_segs: list[tuple[int, int]] = []
        kept_epi_segs: list[tuple[int, int]] = []
        clipped_any = False

        for s, e in segs:
            # Surviving portion upstream of excision
            if s < exc_start:
                ms = s
                me = min(e, exc_start - 1)
                if ms <= me:
                    kept_main_segs.append((ms, me))
                if e >= exc_start:
                    clipped_any = True
            # Surviving portion downstream of excision (shifted left by exc_len)
            if e > exc_end:
                ms = max(s, exc_end + 1) - exc_len
                me = e - exc_len
                if ms <= me:
                    kept_main_segs.append((ms, me))
                if s <= exc_end:
                    clipped_any = True
            # Excised portion (goes onto circular episome)
            ov_s = max(s, exc_start)
            ov_e = min(e, exc_end)
            if ov_s <= ov_e:
                kept_epi_segs.append((ov_s - exc_start + 1, ov_e - exc_start + 1))

        if kept_main_segs:
            # Merge adjacent pieces if a single segment was split across the excision junction
            merged_main: list[tuple[int, int]] = []
            for ms, me in sorted(kept_main_segs):
                if merged_main and ms <= merged_main[-1][1] + 1:
                    merged_main[-1] = (merged_main[-1][0], max(merged_main[-1][1], me))
                else:
                    merged_main.append((ms, me))
            cloned = ann.clone()
            cloned.segments = merged_main
            cloned.start = merged_main[0][0]
            cloned.end = merged_main[-1][1]
            cloned.wrap_around = False
            if clipped_any or len(merged_main) < len(segs):
                tag = f"Modified by {recombinase} excision"
                cloned.notes = f"{cloned.notes}; {tag}" if cloned.notes else tag
            main_anns.append(cloned)

        if kept_epi_segs:
            cloned_e = ann.clone()
            cloned_e.segments = sorted(kept_epi_segs)
            cloned_e.start = cloned_e.segments[0][0]
            cloned_e.end = cloned_e.segments[-1][1]
            cloned_e.wrap_around = False
            epi_anns.append(cloned_e)

    return main_anns, epi_anns


def _propagate_annotations_inversion(
    annotations: Sequence[SequenceAnnotation],
    seq_len: int,
    inv_start: int,
    inv_end: int,
    site_a: DetectedSite,
    site_b: DetectedSite,
    recombinase: str,
) -> list[SequenceAnnotation]:
    """Propagate annotations across inversion `[inv_start..inv_end]` (mirror coords & flip strand)."""
    out_anns: list[SequenceAnnotation] = []
    site_a_set = set(range(site_a.start, site_a.end + 1))
    site_b_set = set(range(site_b.start, site_b.end + 1))

    for ann in annotations:
        segs = ann.resolved_segments(max_len=seq_len)
        if not segs:
            continue

        if _is_recomb_annotation(ann):
            ann_pos = {p for s, e in segs for p in range(s, e + 1)}
            if len(ann_pos & site_a_set) >= 10 or len(ann_pos & site_b_set) >= 10:
                continue

        fully_inside = all(inv_start <= s and e <= inv_end for s, e in segs)
        fully_outside = all(e < inv_start or s > inv_end for s, e in segs)

        if fully_outside:
            out_anns.append(ann.clone())
        elif fully_inside:
            mirrored = sorted((inv_start + inv_end - e, inv_start + inv_end - s) for s, e in segs)
            cloned = ann.clone()
            cloned.segments = mirrored
            cloned.start = mirrored[0][0]
            cloned.end = mirrored[-1][1]
            cloned.wrap_around = False
            if cloned.strand == "+":
                cloned.strand = "-"
            elif cloned.strand == "-":
                cloned.strand = "+"
            out_anns.append(cloned)
        else:
            # Feature spans an inversion breakpoint: keep outside portion and flag truncation
            outside_segs: list[tuple[int, int]] = []
            for s, e in segs:
                if s < inv_start:
                    outside_segs.append((s, min(e, inv_start - 1)))
                if e > inv_end:
                    outside_segs.append((max(s, inv_end + 1), e))
            if outside_segs:
                cloned = ann.clone()
                cloned.segments = sorted(outside_segs)
                cloned.start = cloned.segments[0][0]
                cloned.end = cloned.segments[-1][1]
                cloned.wrap_around = False
                tag = f"Disrupted by {recombinase} inversion"
                cloned.notes = f"{cloned.notes}; {tag}" if cloned.notes else tag
                out_anns.append(cloned)

    return out_anns


def recombine_site_pair(
    record: SequenceRecord,
    site_a: DetectedSite,
    site_b: DetectedSite,
    *,
    include_episome: bool = False,
    allow_low_activity: bool = False,
) -> tuple[RecombinationProduct, RecombinationProduct | None]:
    """Perform exact single-step strand exchange between compatible sites `site_a` and `site_b`."""
    if not are_sites_compatible(site_a, site_b, allow_low_activity=allow_low_activity):
        raise ValueError(
            f"Sites {site_a.site_id} ({site_a.motif_name}) and {site_b.site_id} ({site_b.motif_name}) "
            "are not compatible for recombination."
        )

    work_rec = record
    s_a, s_b = site_a, site_b
    # If circular and either site wraps the origin, rotate origin safely away from both sites
    if work_rec.is_circular and (s_a.wraps_origin or s_b.wraps_origin):
        seq_len = len(_clean_dna(work_rec.ungapped_sequence_str))
        occ = _occupied_positions(s_a.start, s_a.length, seq_len, True) | _occupied_positions(
            s_b.start, s_b.length, seq_len, True
        )
        free_pos = next((p for p in range(1, seq_len + 1) if p not in occ), 1)
        work_rec = _rotate_record_1based(work_rec, free_pos)
        re_sites = find_recombination_sites(
            work_rec,
            recombinases=[s_a.recombinase],
            max_arm_mismatches=max(s_a.mismatches, s_b.mismatches),
        )
        # Re-locate by relative shifted positions
        shift = (free_pos - 1) % seq_len
        exp_a = ((s_a.start - 1 - shift) % seq_len) + 1
        exp_b = ((s_b.start - 1 - shift) % seq_len) + 1
        s_a = next(x for x in re_sites if x.start == exp_a and x.strand == s_a.strand)
        s_b = next(x for x in re_sites if x.start == exp_b and x.strand == s_b.strand)

    if s_a.start > s_b.start:
        s_a, s_b = s_b, s_a

    seq = _clean_dna(work_rec.ungapped_sequence_str)
    n = len(seq)
    recomb = s_a.recombinase
    warnings: list[str] = []

    if s_a.strand == s_b.strand:
        # ---- Direct repeats -> Excision ----
        cut_a = s_a.spacer_end
        cut_b = s_b.spacer_end
        exc_start = cut_a + 1
        exc_end = cut_b
        main_seq = seq[:cut_a] + seq[cut_b:]
        epi_seq_raw = seq[cut_a:cut_b]

        scar_len = (cut_a - s_a.start + 1) + (s_b.end - cut_b)
        scar_start = s_a.start
        scar_end = scar_start + scar_len - 1
        scar_seq = main_seq[scar_start - 1 : scar_end]
        scar_motif = _identify_motif_exact(scar_seq, s_a.strand, recomb)
        scar_name = scar_motif.name if scar_motif else s_a.motif_name

        if scar_name == "lox72":
            warnings.append(LOX72_REVERSAL_NOTE)

        main_anns, epi_anns = _propagate_annotations_excision(
            work_rec.annotations, n, exc_start, exc_end, s_a, s_b, recomb
        )
        scar_note = f"Retained {scar_name} scar from {recomb} excision ({s_a.site_id} x {s_b.site_id})"
        if scar_name == "lox72":
            scar_note = f"{scar_note} | {LOX72_REVERSAL_NOTE}"
        main_anns.append(
            SequenceAnnotation(
                label=scar_name[:12],
                name=scar_name,
                start=scar_start,
                end=scar_end,
                category="Recombination Site",
                color=_RECOMB_SITE_COLOR,
                strand=s_a.strand,
                segments=[(scar_start, scar_end)],
                notes=scar_note,
            )
        )

        delta_bp = len(main_seq) - n
        step_desc = (
            f"{recomb} excision ({s_a.site_id} x {s_b.site_id}, {exc_end - exc_start + 1} bp removed -> {scar_name} scar)"
        )
        main_name = f"{work_rec.name}_{recomb}_excised"
        main_rec = SequenceRecord.from_str(
            main_name,
            main_seq,
            description=f"{step_desc} ({len(main_seq)} bp)",
            annotations=main_anns,
            topology=work_rec.topology,
            molecule_type="DNA",
            strandedness=work_rec.strandedness,
            methylation=set(work_rec.methylation),
        )
        main_prod = RecombinationProduct(
            name=main_name,
            record=main_rec,
            recombinase_path=(recomb,),
            event_type="Excision",
            steps=[step_desc],
            is_terminal=True,
            is_episome=False,
            delta_bp=delta_bp,
            warnings=list(warnings),
        )

        epi_prod: RecombinationProduct | None = None
        if include_episome and epi_seq_raw:
            # Rotate excised circle so the retained scar starts cleanly at coordinate 1
            b_rel_start = s_b.start - exc_start + 1  # 1-based start of site B's left part inside epi_seq_raw
            epi_unrotated = SequenceRecord.from_str(
                f"{work_rec.name}_{recomb}_episome",
                epi_seq_raw,
                annotations=epi_anns,
                topology="circular",
                molecule_type="DNA",
            )
            epi_rec = _rotate_record_1based(epi_unrotated, b_rel_start)
            epi_scar_len = (cut_b - s_b.start + 1) + (s_a.end - cut_a)
            epi_scar_seq = _clean_dna(epi_rec.ungapped_sequence_str)[:epi_scar_len]
            epi_motif = _identify_motif_exact(epi_scar_seq, s_a.strand, recomb)
            epi_scar_name = epi_motif.name if epi_motif else s_a.motif_name
            epi_warnings: list[str] = []
            epi_scar_note = (
                f"Retained {epi_scar_name} scar on excised episome ({s_a.site_id} x {s_b.site_id})"
            )
            if epi_scar_name == "lox72":
                epi_warnings.append(LOX72_REVERSAL_NOTE)
                epi_scar_note = f"{epi_scar_note} | {LOX72_REVERSAL_NOTE}"
            epi_rec.annotations.append(
                SequenceAnnotation(
                    label=epi_scar_name[:12],
                    name=epi_scar_name,
                    start=1,
                    end=epi_scar_len,
                    category="Recombination Site",
                    color=_RECOMB_SITE_COLOR,
                    strand=s_a.strand,
                    segments=[(1, epi_scar_len)],
                    notes=epi_scar_note,
                )
            )
            epi_rec.description = (
                f"Excised circular episome from {work_rec.name} via {recomb} "
                f"({len(epi_seq_raw)} bp, {epi_scar_name} scar)"
            )
            epi_prod = RecombinationProduct(
                name=epi_rec.name,
                record=epi_rec,
                recombinase_path=(recomb,),
                event_type="Episome",
                steps=[f"Excised episome: {step_desc}"],
                is_terminal=True,
                is_episome=True,
                delta_bp=len(epi_seq_raw),
                warnings=epi_warnings,
            )

        return main_prod, epi_prod

    # ---- Inverted repeats -> Inversion ----
    inv_start = s_a.spacer_end + 1
    inv_end = s_b.spacer_start - 1
    if inv_start > inv_end:
        raise ValueError("Overlapping recombination spacers cannot be inverted.")

    inv_seq = seq[: s_a.spacer_end] + _revcomp(seq[s_a.spacer_end : s_b.spacer_start - 1]) + seq[s_b.spacer_start - 1 :]

    # Compute exact new breakpoint site spans (lengths may shift if e.g. FRT-48 x FRT-34)
    new_a_right_len = s_b.spacer_start - s_b.start
    new_a_start = s_a.start
    new_a_end = s_a.spacer_end + new_a_right_len
    new_a_seq = inv_seq[new_a_start - 1 : new_a_end]
    new_a_motif = _identify_motif_exact(new_a_seq, s_a.strand, recomb)
    new_a_name = new_a_motif.name if new_a_motif else s_a.motif_name

    new_b_left_len = s_a.end - s_a.spacer_end
    new_b_start = s_b.spacer_start - new_b_left_len
    new_b_end = s_b.end
    new_b_seq = inv_seq[new_b_start - 1 : new_b_end]
    new_b_motif = _identify_motif_exact(new_b_seq, s_b.strand, recomb)
    new_b_name = new_b_motif.name if new_b_motif else s_b.motif_name

    if "lox72" in (new_a_name, new_b_name):
        warnings.append(LOX72_REVERSAL_NOTE)

    inv_anns = _propagate_annotations_inversion(
        work_rec.annotations, n, inv_start, inv_end, s_a, s_b, recomb
    )
    for b_name, b_s, b_e, b_strand in (
        (new_a_name, new_a_start, new_a_end, s_a.strand),
        (new_b_name, new_b_start, new_b_end, s_b.strand),
    ):
        note = f"Recombinant {b_name} site from {recomb} inversion ({s_a.site_id} x {s_b.site_id})"
        if b_name == "lox72":
            note = f"{note} | {LOX72_REVERSAL_NOTE}"
        inv_anns.append(
            SequenceAnnotation(
                label=b_name[:12],
                name=b_name,
                start=b_s,
                end=b_e,
                category="Recombination Site",
                color=_RECOMB_SITE_COLOR,
                strand=b_strand,
                segments=[(b_s, b_e)],
                notes=note,
            )
        )

    step_desc = (
        f"{recomb} inversion ({s_a.site_id} x {s_b.site_id}, {inv_end - inv_start + 1} bp inverted "
        f"-> {new_a_name} / {new_b_name})"
    )
    inv_name = f"{work_rec.name}_{recomb}_inverted"
    inv_rec = SequenceRecord.from_str(
        inv_name,
        inv_seq,
        description=f"{step_desc} ({len(inv_seq)} bp)",
        annotations=inv_anns,
        topology=work_rec.topology,
        molecule_type="DNA",
        strandedness=work_rec.strandedness,
        methylation=set(work_rec.methylation),
    )
    inv_prod = RecombinationProduct(
        name=inv_name,
        record=inv_rec,
        recombinase_path=(recomb,),
        event_type="Inversion",
        steps=[step_desc],
        is_terminal=True,
        is_episome=False,
        delta_bp=0,
        warnings=list(warnings),
    )
    return inv_prod, None


def _compatible_pairs(
    sites: Sequence[DetectedSite],
    *,
    allow_low_activity: bool = False,
) -> list[tuple[DetectedSite, DetectedSite]]:
    pairs: list[tuple[DetectedSite, DetectedSite]] = []
    for i in range(len(sites)):
        for j in range(i + 1, len(sites)):
            if are_sites_compatible(sites[i], sites[j], allow_low_activity=allow_low_activity):
                pairs.append((sites[i], sites[j]))
    return pairs


def simulate_recombination(
    record: SequenceRecord,
    recombinase: str,
    *,
    include_intermediates: bool = False,
    include_episome: bool = False,
    max_arm_mismatches: int = 0,
    max_depth: int = 6,
    max_states: int = 48,
) -> list[RecombinationProduct]:
    """Run multi-step site-specific recombination cascade for a single recombinase.

    Handles direct-repeat excision, simple 2-site inversion, irreversible
    `lox66 x lox71 -> lox72` locks, 3-loxP constructs, and multi-step FLEx/DIO
    (inversion -> excision) switches.
    """
    rec_norm = next(
        (r for r in RECOMBINASE_ORDER if r.lower() == str(recombinase).strip().lower()),
        None,
    )
    if rec_norm is None:
        raise ValueError(f"Unsupported recombinase: {recombinase!r}")

    orig_seq = _clean_dna(record.ungapped_sequence_str)
    orig_len = len(orig_seq)
    if orig_len == 0:
        return []

    visited_seqs: set[str] = {orig_seq}
    # State tuple: (record, steps, warnings, event_types, depth)
    queue: deque[tuple[SequenceRecord, list[str], list[str], list[str], int]] = deque(
        [(record.clone(), [], [], [], 0)]
    )
    discovered: list[tuple[SequenceRecord, list[str], list[str], list[str], bool]] = []
    episomes: list[RecombinationProduct] = []
    seen_episome_seqs: set[str] = set()

    while queue and len(visited_seqs) < max_states:
        cur_rec, cur_steps, cur_warns, cur_evts, depth = queue.popleft()
        sites = find_recombination_sites(
            cur_rec, recombinases=[rec_norm], max_arm_mismatches=max_arm_mismatches
        )
        pairs = _compatible_pairs(sites, allow_low_activity=False)

        has_excision_child = False
        has_new_child = False

        if depth < max_depth:
            for s_a, s_b in pairs:
                try:
                    prod, epi = recombine_site_pair(
                        cur_rec, s_a, s_b, include_episome=include_episome
                    )
                except ValueError:
                    continue

                if epi is not None:
                    e_seq = _clean_dna(epi.record.ungapped_sequence_str)
                    if e_seq and e_seq not in seen_episome_seqs:
                        seen_episome_seqs.add(e_seq)
                        episomes.append(epi)

                if prod.event_type == "Excision":
                    has_excision_child = True

                nxt_seq = _clean_dna(prod.record.ungapped_sequence_str)
                if nxt_seq in visited_seqs:
                    continue
                visited_seqs.add(nxt_seq)
                has_new_child = True

                nxt_steps = cur_steps + prod.steps
                nxt_warns = list(dict.fromkeys(cur_warns + prod.warnings))
                nxt_evts = cur_evts + [prod.event_type]
                queue.append((prod.record, nxt_steps, nxt_warns, nxt_evts, depth + 1))

        if depth > 0:
            is_terminal = (not has_excision_child) and (not has_new_child)
            discovered.append((cur_rec, cur_steps, cur_warns, cur_evts, is_terminal))

    # Build clean RecombinationProduct list
    products: list[RecombinationProduct] = []
    term_idx = 0
    inter_idx = 0
    for rec_out, steps, warns, evts, is_term in discovered:
        if not is_term and not include_intermediates:
            continue
        if "Inversion" in evts and "Excision" in evts:
            ev_label = "FLEx / DIO"
        elif evts and all(e == "Excision" for e in evts):
            ev_label = "Excision"
        elif evts and all(e == "Inversion" for e in evts):
            ev_label = "Inversion"
        else:
            ev_label = " + ".join(dict.fromkeys(evts)) or "Recombined"

        if is_term:
            term_idx += 1
            suffix = f"_{term_idx}" if sum(1 for d in discovered if d[4]) > 1 else ""
            prod_name = f"{record.name}_+{rec_norm}{suffix}"
        else:
            inter_idx += 1
            prod_name = f"{record.name}_+{rec_norm}_partial_{inter_idx}"

        rec_final = rec_out.clone()
        rec_final.name = prod_name
        rec_final.description = (
            f"{ev_label} via {rec_norm} ({len(rec_final.ungapped_sequence_str)} bp): "
            + " -> ".join(steps)
        )
        products.append(
            RecombinationProduct(
                name=prod_name,
                record=rec_final,
                recombinase_path=(rec_norm,),
                event_type=ev_label,
                steps=steps,
                is_terminal=is_term,
                is_episome=False,
                delta_bp=len(rec_final.ungapped_sequence_str) - orig_len,
                warnings=warns,
            )
        )

    # Sort terminal products first, then intermediates, then episomes
    products.sort(key=lambda p: (0 if p.is_terminal else 1, len(p.steps), p.record.ungapped_length, p.name))
    if include_episome:
        products.extend(episomes)
    return products


def simulate_recombination_sequence(
    record: SequenceRecord,
    recombinases: Sequence[str],
    *,
    include_intermediates: bool = True,
    include_episome: bool = False,
    max_arm_mismatches: int = 0,
) -> list[RecombinationProduct]:
    """Run an ordered sequence of recombinases (e.g., `['Flp', 'Cre']`), emitting intermediate & final alleles."""
    seq_names: list[RecombinaseName] = []
    for r in recombinases:
        norm = next((x for x in RECOMBINASE_ORDER if x.lower() == str(r).strip().lower()), None)
        if norm is not None:
            seq_names.append(norm)
    if not seq_names:
        return []
    if len(seq_names) == 1:
        return simulate_recombination(
            record,
            seq_names[0],
            include_intermediates=False,
            include_episome=include_episome,
            max_arm_mismatches=max_arm_mismatches,
        )

    orig_len = len(_clean_dna(record.ungapped_sequence_str))
    # Frontier: list of (record, path_tuple, steps, warns)
    frontier: list[tuple[SequenceRecord, tuple[str, ...], list[str], list[str]]] = [
        (record.clone(), (), [], [])
    ]
    out: list[RecombinationProduct] = []
    seen_out_sigs: set[tuple[tuple[str, ...], str]] = set()
    episomes: list[RecombinationProduct] = []

    for stage_idx, r_name in enumerate(seq_names):
        is_last_stage = stage_idx == len(seq_names) - 1
        next_frontier: list[tuple[SequenceRecord, tuple[str, ...], list[str], list[str]]] = []

        for cur_rec, cur_path, cur_steps, cur_warns in frontier:
            stage_prods = simulate_recombination(
                cur_rec,
                r_name,
                include_intermediates=False,
                include_episome=include_episome,
                max_arm_mismatches=max_arm_mismatches,
            )
            main_stage = [p for p in stage_prods if not p.is_episome]
            if include_episome:
                for ep in stage_prods:
                    if ep.is_episome:
                        ep.recombinase_path = cur_path + (r_name,)
                        episomes.append(ep)

            if not main_stage:
                # Recombinase had no active sites on this intermediate; carry forward unchanged
                nxt_path = cur_path + (r_name,)
                nxt_steps = cur_steps + [f"{r_name}: no compatible sites"]
                next_frontier.append((cur_rec, nxt_path, nxt_steps, cur_warns))
                if is_last_stage and cur_steps:
                    nxt_seq = _clean_dna(cur_rec.ungapped_sequence_str)
                    sig = (nxt_path, nxt_seq)
                    if sig not in seen_out_sigs:
                        seen_out_sigs.add(sig)
                        path_str = "->".join(nxt_path)
                        rec_copy = cur_rec.clone()
                        rec_copy.name = f"{record.name}_{path_str}"
                        rec_copy.description = (
                            f"Sequential {path_str} ({len(nxt_seq)} bp): " + " ; ".join(nxt_steps)
                        )
                        out.append(
                            RecombinationProduct(
                                name=rec_copy.name,
                                record=rec_copy,
                                recombinase_path=nxt_path,
                                event_type="Sequence",
                                steps=nxt_steps,
                                is_terminal=True,
                                is_episome=False,
                                delta_bp=len(nxt_seq) - orig_len,
                                warnings=list(cur_warns),
                            )
                        )
                continue

            for sp in main_stage:
                nxt_path = cur_path + (r_name,)
                nxt_steps = cur_steps + sp.steps
                nxt_warns = list(dict.fromkeys(cur_warns + sp.warnings))
                nxt_seq = _clean_dna(sp.record.ungapped_sequence_str)
                next_frontier.append((sp.record, nxt_path, nxt_steps, nxt_warns))

                if is_last_stage or include_intermediates:
                    sig = (nxt_path, nxt_seq)
                    if sig in seen_out_sigs:
                        continue
                    seen_out_sigs.add(sig)
                    path_str = "->".join(nxt_path)
                    rec_copy = sp.record.clone()
                    rec_copy.name = f"{record.name}_{path_str}"
                    rec_copy.description = (
                        f"Sequential {path_str} ({len(nxt_seq)} bp): " + " ; ".join(nxt_steps)
                    )
                    out.append(
                        RecombinationProduct(
                            name=rec_copy.name,
                            record=rec_copy,
                            recombinase_path=nxt_path,
                            event_type=sp.event_type if stage_idx == 0 else "Sequence",
                            steps=nxt_steps,
                            is_terminal=is_last_stage,
                            is_episome=False,
                            delta_bp=len(nxt_seq) - orig_len,
                            warnings=nxt_warns,
                        )
                    )

        frontier = next_frontier

    if include_episome:
        out.extend(episomes)
    return out


def simulate_recombination_combinations(
    record: SequenceRecord,
    recombinases: Sequence[str] | None = None,
    *,
    include_episome: bool = False,
    max_arm_mismatches: int = 0,
) -> list[RecombinationProduct]:
    """Evaluate all non-empty recombinase combinations (and order-dependent permutations) for mixed-site constructs."""
    if recombinases is None:
        sites = find_recombination_sites(record, max_arm_mismatches=max_arm_mismatches)
        active = [
            r
            for r in RECOMBINASE_ORDER
            if len([s for s in sites if s.recombinase == r and not s.is_low_activity]) >= 2
        ]
    else:
        active = [
            r
            for r in RECOMBINASE_ORDER
            if any(r.lower() == str(x).strip().lower() for x in recombinases)
        ]

    if not active:
        return []

    results: list[RecombinationProduct] = []
    # 1. Individual recombinases (+Cre, +Flp, ...)
    for r in active:
        singles = simulate_recombination(
            record,
            r,
            include_intermediates=False,
            include_episome=include_episome,
            max_arm_mismatches=max_arm_mismatches,
        )
        results.extend(singles)

    # 2. Multi-recombinase combinations (detecting order-dependent outcomes for interleaved sites)
    for k in range(2, len(active) + 1):
        for combo in combinations(active, k):
            # Evaluate every ordering of `combo`; collapse identical final sequences across orders
            by_seq: dict[str, tuple[list[tuple[str, ...]], RecombinationProduct]] = {}
            for perm in permutations(combo):
                seq_prods = simulate_recombination_sequence(
                    record,
                    perm,
                    include_intermediates=False,
                    include_episome=False,
                    max_arm_mismatches=max_arm_mismatches,
                )
                for p in seq_prods:
                    if not p.is_terminal or p.is_episome:
                        continue
                    s_key = _clean_dna(p.record.ungapped_sequence_str)
                    if s_key not in by_seq:
                        by_seq[s_key] = ([perm], p)
                    else:
                        by_seq[s_key][0].append(perm)

            order_dependent = len(by_seq) > 1
            for s_key, (orders, prod) in by_seq.items():
                if not order_dependent:
                    label_path = "+".join(combo)
                    prod.name = f"{record.name}_+{label_path}"
                    prod.record.name = prod.name
                    prod.recombinase_path = combo
                else:
                    order_str = "->".join(orders[0])
                    prod.name = f"{record.name}_{order_str}"
                    prod.record.name = prod.name
                    prod.recombinase_path = orders[0]
                    note = f"Order-dependent outcome ({order_str}; interleaved sites)"
                    if note not in prod.warnings:
                        prod.warnings.append(note)
                results.append(prod)

    return results
