"""Pure-Python virtual PCR simulation engine and gel-lane adapter.

Implements Plan 001 (Virtual PCR Workflow & Gel Simulation) with zero Qt
dependencies (ADR-001) so all simulations can be unit-tested headlessly and
reused across Virtual PCR, Cre/FRT genotyping, and Cloning.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import re
from typing import Literal, Sequence

from ..constants import COMPLEMENT_MAP
from .gel import (
    BUILTIN_LADDERS,
    GelBand,
    GelLadder,
    GelLane,
    build_ladder_lane,
    compute_lane_band_intensities,
    format_size_label,
    get_all_ladders,
)
from .sequence import SequenceAnnotation, SequenceRecord
from .splicing import extract_spliced_isoforms

_IUPAC_MATCHES: dict[str, frozenset[str]] = {
    "A": frozenset("A"),
    "C": frozenset("C"),
    "G": frozenset("G"),
    "T": frozenset("T"),
    "R": frozenset("AG"),
    "Y": frozenset("CT"),
    "S": frozenset("GC"),
    "W": frozenset("AT"),
    "K": frozenset("GT"),
    "M": frozenset("AC"),
    "B": frozenset("CGT"),
    "D": frozenset("AGT"),
    "H": frozenset("ACT"),
    "V": frozenset("ACG"),
    "N": frozenset("ACGT"),
}

_PRIMER3_NOTE_SET_RE = re.compile(r"\[Set#(\d+)\]", re.IGNORECASE)
_PRIMER3_NAME_SET_RE = re.compile(
    r"(?:^|[_\-\s])P(\d+)[_\-](?:F|R|FWD|REV|LEFT|RIGHT|L|O)(?:$|[_\-\s])",
    re.IGNORECASE,
)
_EXPLICIT_PRIMER_5TO3_RE = re.compile(
    r"5['′]?-([ACGTURYKMSWBDHVN]{6,})-3['′]?",
    re.IGNORECASE,
)
_REVERSE_PRIMER_NAME_RE = re.compile(
    r"(?:^|[_\-\s])(?:R\d*|REV(?:ERSE)?|RIGHT|DOWN(?:STREAM)?|ANTI(?:SENSE)?|P\d+[_\-](?:R|REV|RIGHT))(?:$|[_\-\s])",
    re.IGNORECASE,
)


def clean_dna_sequence(raw: str) -> str:
    """Return uppercase ungapped DNA sequence (U -> T, non-IUPAC removed)."""
    out: list[str] = []
    for ch in str(raw or "").upper():
        if ch == "U":
            ch = "T"
        if ch in _IUPAC_MATCHES:
            out.append(ch)
    return "".join(out)


def reverse_complement(seq: str) -> str:
    """Return the 5'->3' reverse complement of a DNA/IUPAC sequence."""
    cleaned = clean_dna_sequence(seq)
    return cleaned.translate(COMPLEMENT_MAP)[::-1]


def _base_matches(primer_base: str, template_base: str) -> bool:
    p_set = _IUPAC_MATCHES.get(primer_base)
    t_set = _IUPAC_MATCHES.get(template_base)
    return bool(p_set and t_set and (p_set & t_set))


@dataclass(frozen=True)
class Primer:
    """Single PCR primer (5' -> 3') with optional explicit 5' non-binding tail."""

    name: str
    sequence: str
    tail_5prime: str = ""

    def __post_init__(self) -> None:
        object.__setattr__(self, "name", str(self.name or "Primer").strip() or "Primer")
        object.__setattr__(self, "sequence", clean_dna_sequence(self.sequence))
        object.__setattr__(self, "tail_5prime", clean_dna_sequence(self.tail_5prime))

    @property
    def full_sequence(self) -> str:
        """Full 5'->3' oligo sequence including any explicit 5' tail."""
        if self.tail_5prime and not self.sequence.startswith(self.tail_5prime):
            return self.tail_5prime + self.sequence
        return self.sequence


@dataclass(frozen=True)
class PrimerSet:
    """Named collection of 2 or more primers used together in one reaction."""

    name: str
    primers: tuple[Primer, ...]

    def __post_init__(self) -> None:
        object.__setattr__(self, "name", str(self.name or "Primer Set").strip() or "Primer Set")
        object.__setattr__(self, "primers", tuple(self.primers))


@dataclass(frozen=True)
class GenotypingSample:
    """Named genotyping sample combining 0, 1, or more allele template names."""

    name: str
    template_names: tuple[str, ...]

    def __post_init__(self) -> None:
        object.__setattr__(self, "name", str(self.name or "Sample").strip() or "Sample")
        object.__setattr__(self, "template_names", tuple(self.template_names))


@dataclass(frozen=True)
class PrimerBindingSite:
    """Predicted 3'-anchored binding site of a primer on a template."""

    primer_name: str
    template_name: str
    strand: Literal["+", "-"]
    bind_start: int
    bind_end: int
    matched_length: int
    mismatches: int
    tail_5prime: str = ""
    wraps_origin: bool = False


@dataclass
class PcrAmplicon:
    """Predicted PCR product with propagated annotations."""

    name: str
    sequence: str
    length: int
    template_name: str
    primer_set_name: str
    fwd_site: PrimerBindingSite
    rev_site: PrimerBindingSite
    isoform_name: str = ""
    annotations: list[SequenceAnnotation] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    suppressed_by: str = ""

    def to_sequence_record(self) -> SequenceRecord:
        """Convert this amplicon into a linear DNA SequenceRecord."""
        return SequenceRecord.from_str(
            self.name,
            self.sequence,
            description=(
                f"PCR product ({self.length} bp) from {self.template_name} "
                f"[{self.fwd_site.primer_name} + {self.rev_site.primer_name}]"
            ),
            annotations=[ann.clone() for ann in self.annotations],
            topology="linear",
            molecule_type="DNA",
        )


def primer_from_record(record: SequenceRecord) -> Primer:
    """Create a Primer from a SequenceRecord (e.g., an open primer window)."""
    return Primer(name=record.name, sequence=record.ungapped_sequence_str)


def _finalize_annotated_primer_group(
    entries: list[tuple[SequenceAnnotation, int, str, bool, str]],
) -> list[Primer]:
    """Convert raw `(ann, start_pos, frag, is_rev, tail)` entries into 5'->3' Primers.

    Explicit `strand == "-"` or `5'-...-3'` note orientation is always honored.
    When an annotated set has >=2 primers and none is marked on the `-` strand
    (common when annotating primers manually with default `+` or `*` strand or
    importing uncomplemented GenBank `primer_bind` features), reverse-named
    primers—or, for a 2-primer pair, the downstream primer—are reverse complemented.
    """
    if not entries:
        return []

    rev_flags = [item[3] for item in entries]
    if len(entries) >= 2 and not any(rev_flags):
        name_rev = [
            bool(
                _REVERSE_PRIMER_NAME_RE.search(ann.name or "")
                or _REVERSE_PRIMER_NAME_RE.search(ann.label or "")
            )
            for ann, _pos, _frag, _is_rev, _tail in entries
        ]
        if any(name_rev) and not all(name_rev):
            rev_flags = name_rev
        elif len(entries) == 2 and entries[0][1] != entries[1][1]:
            downstream_idx = 0 if entries[0][1] > entries[1][1] else 1
            rev_flags[downstream_idx] = True

    out: list[Primer] = []
    for (ann, _pos, frag, _raw_rev, tail), is_rev in zip(entries, rev_flags):
        seq = reverse_complement(frag) if is_rev else frag
        out.append(
            Primer(
                name=ann.name or ann.label or "Primer",
                sequence=seq,
                tail_5prime=tail,
            )
        )
    return out


def _collect_annotated_primer_entries(
    record: SequenceRecord,
) -> list[tuple[SequenceAnnotation, int, str, bool, str, int | None]]:
    raw_seq = clean_dna_sequence(record.ungapped_sequence_str)
    n = len(raw_seq)
    if n == 0:
        return []

    entries: list[tuple[SequenceAnnotation, int, str, bool, str, int | None]] = []
    for ann in record.annotations:
        if not ann.is_primer:
            continue
        segs = ann.resolved_segments(max_len=n)
        if not segs:
            continue
        frag = "".join(raw_seq[s - 1 : e] for s, e in segs if 1 <= s <= e <= n)
        if not frag:
            continue

        is_rev = ann.strand == "-"
        if not is_rev:
            m_seq = _EXPLICIT_PRIMER_5TO3_RE.search(ann.notes or "")
            if m_seq:
                noted = clean_dna_sequence(m_seq.group(1))
                rc_frag = reverse_complement(frag)
                if noted.endswith(rc_frag) and not noted.endswith(frag):
                    is_rev = True

        tail = clean_dna_sequence(getattr(ann, "tail_5prime", "") or "")
        set_num: int | None = None
        m_note = _PRIMER3_NOTE_SET_RE.search(ann.notes or "")
        if m_note:
            set_num = int(m_note.group(1))
        else:
            for candidate in (ann.name or "", ann.label or ""):
                m_name = _PRIMER3_NAME_SET_RE.search(candidate)
                if m_name:
                    set_num = int(m_name.group(1))
                    break

        entries.append((ann, segs[0][0], frag, is_rev, tail, set_num))
    return entries


def extract_primers_from_annotations(record: SequenceRecord) -> list[Primer]:
    """Extract Primer objects from `SequenceAnnotation.is_primer` features."""
    raw_entries = _collect_annotated_primer_entries(record)
    if not raw_entries:
        return []
    return _finalize_annotated_primer_group(
        [(ann, pos, frag, is_rev, tail) for ann, pos, frag, is_rev, tail, _sn in raw_entries]
    )


def extract_primer_sets_from_annotations(
    record: SequenceRecord,
    *,
    default_set_name: str = "Set 1",
) -> list[PrimerSet]:
    """Group annotated primer features into PrimerSets (preserving Primer3 `[Set#N]` groups)."""
    raw_entries = _collect_annotated_primer_entries(record)
    if not raw_entries:
        return []

    tagged_groups: dict[int, list[tuple[SequenceAnnotation, int, str, bool, str]]] = {}
    untagged: list[tuple[SequenceAnnotation, int, str, bool, str]] = []

    for ann, pos, frag, is_rev, tail, set_num in raw_entries:
        item = (ann, pos, frag, is_rev, tail)
        if set_num is not None:
            tagged_groups.setdefault(set_num, []).append(item)
        else:
            untagged.append(item)

    sets: list[PrimerSet] = []
    for num in sorted(tagged_groups):
        sets.append(PrimerSet(f"Set {num}", tuple(_finalize_annotated_primer_group(tagged_groups[num]))))
    if untagged:
        label = default_set_name if not sets else "Annotated Primers"
        sets.append(PrimerSet(label, tuple(_finalize_annotated_primer_group(untagged))))
    return sets


def _scan_strand_binding_sites(
    template_seq: str,
    template_name: str,
    primer: Primer,
    strand: Literal["+", "-"],
    circular: bool,
    min_3prime_match: int,
    max_mismatches: int,
    max_3prime_mismatches: int,
) -> list[PrimerBindingSite]:
    n = len(template_seq)
    p_seq = primer.sequence
    p_len = len(p_seq)
    if n == 0 or p_len == 0:
        return []

    anchor_len = min(max(1, int(min_3prime_match)), p_len)
    if anchor_len > n:
        return []

    search_seq = template_seq if strand == "+" else reverse_complement(template_seq)
    ext_seq = search_seq + search_seq[: p_len - 1] if circular else search_seq
    max_anchor_start = n if circular else (n - anchor_len + 1)

    anchor = p_seq[p_len - anchor_len :]
    prefix = p_seq[: p_len - anchor_len]
    sites: list[PrimerBindingSite] = []

    for pos in range(max(0, max_anchor_start)):
        anchor_mm = 0
        for i in range(anchor_len):
            if not _base_matches(anchor[i], ext_seq[pos + i]):
                anchor_mm += 1
                if anchor_mm > max_3prime_mismatches:
                    break
        if anchor_mm > max_3prime_mismatches:
            continue

        total_mm = anchor_mm
        score = 0
        best_score = 0
        best_prefix = 0
        best_mm = anchor_mm

        for k in range(1, len(prefix) + 1):
            t_idx = pos - k
            if t_idx < 0:
                if not circular:
                    break
                t_base = search_seq[t_idx % n]
            else:
                t_base = search_seq[t_idx]
            p_base = prefix[len(prefix) - k]
            if _base_matches(p_base, t_base):
                score += 1
                if score > best_score:
                    best_score = score
                    best_prefix = k
                    best_mm = total_mm
            else:
                total_mm += 1
                if total_mm > max_mismatches:
                    break
                score -= 2

        matched_len = anchor_len + best_prefix
        unmatched_5prime = prefix[: len(prefix) - best_prefix]
        full_tail = primer.tail_5prime + unmatched_5prime

        s_start = (pos - best_prefix) % n if circular else (pos - best_prefix)
        s_end = (pos + anchor_len - 1) % n if circular else (pos + anchor_len - 1)

        if strand == "+":
            bind_start = s_start + 1
            bind_end = s_end + 1
        else:
            bind_start = n - s_end
            bind_end = n - s_start
        wraps = circular and (bind_start > bind_end)

        sites.append(
            PrimerBindingSite(
                primer_name=primer.name,
                template_name=template_name,
                strand=strand,
                bind_start=bind_start,
                bind_end=bind_end,
                matched_length=matched_len,
                mismatches=best_mm,
                tail_5prime=full_tail,
                wraps_origin=wraps,
            )
        )

    return sites


def find_primer_binding_sites(
    template: SequenceRecord,
    primer: Primer,
    *,
    min_3prime_match: int = 12,
    max_mismatches: int = 2,
    max_3prime_mismatches: int = 0,
) -> list[PrimerBindingSite]:
    """Find all 3'-anchored binding sites of `primer` on both strands of `template`."""
    t_seq = clean_dna_sequence(template.ungapped_sequence_str)
    circular = bool(template.is_circular)
    fwd = _scan_strand_binding_sites(
        t_seq, template.name, primer, "+", circular,
        min_3prime_match, max_mismatches, max_3prime_mismatches,
    )
    rev = _scan_strand_binding_sites(
        t_seq, template.name, primer, "-", circular,
        min_3prime_match, max_mismatches, max_3prime_mismatches,
    )
    return sorted(fwd + rev, key=lambda s: (s.bind_start, 0 if s.strand == "+" else 1))


def _extract_circular_slice(seq: str, start_1based: int, length: int) -> str:
    n = len(seq)
    if n == 0 or length <= 0:
        return ""
    idx = (start_1based - 1) % n
    out: list[str] = []
    rem = length
    while rem > 0:
        chunk = seq[idx : min(n, idx + rem)]
        out.append(chunk)
        rem -= len(chunk)
        idx = 0
    return "".join(out)


def _propagate_annotations(
    template: SequenceRecord,
    t_len: int,
    amp_start_1based: int,
    core_len: int,
    tail_5prime_len: int,
    circular: bool,
) -> list[SequenceAnnotation]:
    propagated: list[SequenceAnnotation] = []
    if core_len <= 0 or t_len <= 0:
        return propagated

    amp_end_1based = amp_start_1based + core_len - 1
    for ann in template.annotations:
        segs = ann.resolved_segments(max_len=t_len)
        if not segs:
            continue
        new_segs: list[tuple[int, int]] = []
        for s, e in segs:
            if not circular or amp_end_1based <= t_len:
                ov_s = max(s, amp_start_1based)
                ov_e = min(e, amp_end_1based)
                if ov_s <= ov_e:
                    new_segs.append(
                        (
                            ov_s - amp_start_1based + 1 + tail_5prime_len,
                            ov_e - amp_start_1based + 1 + tail_5prime_len,
                        )
                    )
            else:
                part1_len = t_len - amp_start_1based + 1
                wrap_end = amp_end_1based - t_len
                ov1_s, ov1_e = max(s, amp_start_1based), min(e, t_len)
                if ov1_s <= ov1_e:
                    new_segs.append(
                        (
                            ov1_s - amp_start_1based + 1 + tail_5prime_len,
                            ov1_e - amp_start_1based + 1 + tail_5prime_len,
                        )
                    )
                ov2_s, ov2_e = max(s, 1), min(e, wrap_end)
                if ov2_s <= ov2_e:
                    new_segs.append(
                        (
                            part1_len + ov2_s + tail_5prime_len,
                            part1_len + ov2_e + tail_5prime_len,
                        )
                    )
        if new_segs:
            cloned = ann.clone()
            cloned.segments = new_segs
            cloned.start = new_segs[0][0]
            cloned.end = new_segs[-1][1]
            cloned.wrap_around = False
            propagated.append(cloned)
    return propagated


def simulate_pcr_reaction(
    templates: Sequence[SequenceRecord],
    primer_set: PrimerSet,
    *,
    max_amplicon_bp: int = 15000,
    min_amplicon_bp: int = 20,
    min_3prime_match: int = 12,
    max_mismatches: int = 2,
    max_3prime_mismatches: int = 0,
    isoform_name: str = "",
) -> list[PcrAmplicon]:
    """Simulate a PCR reaction of `primer_set` against one or more `templates`."""
    amplicons: list[PcrAmplicon] = []
    for template in templates:
        t_seq = clean_dna_sequence(template.ungapped_sequence_str)
        n = len(t_seq)
        if n == 0:
            continue
        circular = bool(template.is_circular)

        fwd_sites: list[PrimerBindingSite] = []
        rev_sites: list[PrimerBindingSite] = []
        for primer in primer_set.primers:
            for site in find_primer_binding_sites(
                template,
                primer,
                min_3prime_match=min_3prime_match,
                max_mismatches=max_mismatches,
                max_3prime_mismatches=max_3prime_mismatches,
            ):
                if site.strand == "+":
                    fwd_sites.append(site)
                else:
                    rev_sites.append(site)

        for fwd in fwd_sites:
            for rev in rev_sites:
                if not circular:
                    if rev.bind_end < fwd.bind_start:
                        continue
                    core_len = rev.bind_end - fwd.bind_start + 1
                    if core_len < min_amplicon_bp or core_len > max_amplicon_bp:
                        continue
                    core_seq = t_seq[fwd.bind_start - 1 : rev.bind_end]
                else:
                    if rev.bind_end >= fwd.bind_start:
                        core_len = rev.bind_end - fwd.bind_start + 1
                    else:
                        core_len = (n - fwd.bind_start + 1) + rev.bind_end
                    if core_len < min_amplicon_bp or core_len > max_amplicon_bp:
                        continue
                    core_seq = _extract_circular_slice(t_seq, fwd.bind_start, core_len)

                rev_tail_rc = reverse_complement(rev.tail_5prime) if rev.tail_5prime else ""
                full_seq = fwd.tail_5prime + core_seq + rev_tail_rc
                full_len = len(full_seq)
                if full_len < min_amplicon_bp or full_len > max_amplicon_bp:
                    continue

                anns = _propagate_annotations(
                    template, n, fwd.bind_start, core_len, len(fwd.tail_5prime), circular
                )
                warns: list[str] = []
                if fwd.mismatches > 0 or rev.mismatches > 0:
                    warns.append(
                        f"Mismatches: {fwd.primer_name}={fwd.mismatches}, {rev.primer_name}={rev.mismatches}"
                    )

                iso_suffix = (
                    f" ({isoform_name})"
                    if (isoform_name and isoform_name != template.name)
                    else ""
                )
                amp_name = f"{template.name}{iso_suffix} [{fwd.primer_name}/{rev.primer_name}]"
                amplicons.append(
                    PcrAmplicon(
                        name=amp_name,
                        sequence=full_seq,
                        length=full_len,
                        template_name=template.name,
                        primer_set_name=primer_set.name,
                        fwd_site=fwd,
                        rev_site=rev,
                        isoform_name=isoform_name,
                        annotations=anns,
                        warnings=warns,
                    )
                )

    amplicons.sort(key=lambda a: (-a.length, a.template_name, a.name))
    return amplicons


def simulate_simple_pcr(
    template: SequenceRecord,
    primer_sets: Sequence[PrimerSet],
    *,
    split_pairs: bool = False,
    **opts,
) -> list[tuple[str, str, list[PcrAmplicon]]]:
    """Simulate Simple PCR for one template across one or more PrimerSets.

    Each PrimerSet (containing 2 or more primers) produces its own lane so
    products from different primer pairs/sets are displayed in separate lanes.
    When `split_pairs=True`, distinct `(forward, reverse)` primer pairs within
    a set are further separated into individual lanes.
    """
    lane_specs: list[tuple[str, str, list[PcrAmplicon]]] = []
    multi_sets = len(primer_sets) > 1
    for pset in primer_sets:
        amps = simulate_pcr_reaction([template], pset, **opts)
        if not split_pairs:
            lane_specs.append((pset.name, template.name, amps))
            continue

        if not amps:
            lane_specs.append((pset.name, template.name, []))
            continue

        by_pair: dict[tuple[str, str], list[PcrAmplicon]] = {}
        for amp in amps:
            pair_key = (amp.fwd_site.primer_name, amp.rev_site.primer_name)
            by_pair.setdefault(pair_key, []).append(amp)

        group_lbl = f"{template.name} — {pset.name}" if multi_sets else template.name
        for (fwd_name, rev_name), pair_amps in by_pair.items():
            lane_specs.append((f"{fwd_name} / {rev_name}", group_lbl, pair_amps))
    return lane_specs


def simulate_nested_pcr(
    template: SequenceRecord,
    outer_set: PrimerSet,
    inner_set: PrimerSet,
    **opts,
) -> tuple[list[PcrAmplicon], list[PcrAmplicon]]:
    """Run two-stage Nested PCR: Round 1 (`outer_set`) -> Round 2 (`inner_set`)."""
    round1 = simulate_pcr_reaction([template], outer_set, **opts)
    if not round1:
        return round1, []
    r1_records = [amp.to_sequence_record() for amp in round1]
    round2 = simulate_pcr_reaction(r1_records, inner_set, **opts)
    return round1, round2


def build_standard_genotyping_samples(
    template_names: Sequence[str],
    *,
    include_ntc: bool = True,
) -> list[GenotypingSample]:
    """Build one-click genotyping presets (Hom, pairwise Het, optional NTC)."""
    names = [str(t).strip() for t in template_names if str(t).strip()]
    samples: list[GenotypingSample] = []
    for t in names:
        samples.append(GenotypingSample(name=f"{t}/{t}", template_names=(t,)))
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            samples.append(
                GenotypingSample(
                    name=f"{names[i]}/{names[j]}",
                    template_names=(names[i], names[j]),
                )
            )
    if include_ntc:
        samples.append(GenotypingSample(name="NTC (H2O)", template_names=()))
    return samples


def simulate_genotyping_pcr(
    templates_by_name: dict[str, SequenceRecord],
    samples: Sequence[GenotypingSample],
    primer_sets: Sequence[PrimerSet],
    **opts,
) -> list[tuple[str, str, list[PcrAmplicon]]]:
    """Simulate Genotyping PCR across every `(Sample, PrimerSet)` combination."""
    results: list[tuple[str, str, list[PcrAmplicon]]] = []
    for pset in primer_sets:
        for sample in samples:
            sample_templates = [
                templates_by_name[name]
                for name in sample.template_names
                if name in templates_by_name
            ]
            if not sample_templates:
                results.append((sample.name, pset.name, []))
                continue
            amps = simulate_pcr_reaction(sample_templates, pset, **opts)
            results.append((sample.name, pset.name, amps))
    return results


def _find_terminal_overlap(seq_a: str, seq_b: str, min_overlap: int) -> int:
    max_k = min(len(seq_a), len(seq_b))
    for k in range(max_k, min_overlap - 1, -1):
        if seq_a[-k:] == seq_b[:k]:
            return k
    return 0


def stitch_overlapping_templates(
    templates: Sequence[SequenceRecord],
    *,
    min_overlap: int = 15,
) -> list[SequenceRecord]:
    """Join sequential templates sharing >= `min_overlap` bp terminal overlap."""
    if len(templates) < 2:
        return list(templates)

    cur_seq = clean_dna_sequence(templates[0].ungapped_sequence_str)
    cur_names = [templates[0].name]

    for nxt in templates[1:]:
        nxt_seq = clean_dna_sequence(nxt.ungapped_sequence_str)
        ov = _find_terminal_overlap(cur_seq, nxt_seq, min_overlap)
        if ov > 0:
            cur_seq = cur_seq + nxt_seq[ov:]
            cur_names.append(nxt.name)
            continue
        nxt_rc = reverse_complement(nxt_seq)
        ov_rc = _find_terminal_overlap(cur_seq, nxt_rc, min_overlap)
        if ov_rc > 0:
            cur_seq = cur_seq + nxt_rc[ov_rc:]
            cur_names.append(f"{nxt.name}(rc)")
            continue
        return []

    fused_name = "+".join(cur_names)
    return [
        SequenceRecord.from_str(
            fused_name,
            cur_seq,
            description=f"Overlap-joined intermediate ({len(cur_seq)} bp)",
            topology="linear",
            molecule_type="DNA",
        )
    ]


def simulate_overlap_pcr(
    templates: Sequence[SequenceRecord],
    flanking_set: PrimerSet,
    *,
    min_overlap: int = 15,
    **opts,
) -> tuple[list[SequenceRecord], list[PcrAmplicon]]:
    """Simulate Overlap Extension (SOE) PCR across >=2 overlapping templates."""
    fused = stitch_overlapping_templates(templates, min_overlap=min_overlap)
    if not fused:
        return [], []
    amplicons = simulate_pcr_reaction(fused, flanking_set, **opts)
    return fused, amplicons


def simulate_spliced_pcr(
    primer_set: PrimerSet,
    *,
    genomic_record: SequenceRecord | None = None,
    cdna_records: Sequence[SequenceRecord] = (),
    separate_isoform_lanes: bool = False,
    include_gdna: bool = True,
    **opts,
) -> dict[str, list[PcrAmplicon]]:
    """Simulate PCR on genomic DNA vs. spliced mRNA/cDNA isoforms."""
    lanes: dict[str, list[PcrAmplicon]] = {}
    if genomic_record is not None:
        if include_gdna:
            lanes["gDNA"] = simulate_pcr_reaction([genomic_record], primer_set, **opts)
        isoforms = extract_spliced_isoforms(genomic_record)
    else:
        isoforms = []

    all_cdna: list[SequenceRecord] = list(isoforms) + list(cdna_records)
    if all_cdna:
        if separate_isoform_lanes:
            for iso in all_cdna:
                lane_key = iso.name
                suffix = 2
                while lane_key in lanes:
                    lane_key = f"{iso.name} ({suffix})"
                    suffix += 1
                lanes[lane_key] = simulate_pcr_reaction(
                    [iso], primer_set, isoform_name=iso.name, **opts
                )
        else:
            cdna_amps: list[PcrAmplicon] = []
            for iso in all_cdna:
                cdna_amps.extend(
                    simulate_pcr_reaction([iso], primer_set, isoform_name=iso.name, **opts)
                )
            cdna_amps.sort(key=lambda a: (-a.length, a.isoform_name, a.name))
            lanes["mRNA / cDNA"] = cdna_amps

    return lanes


def deduplicate_amplicons(amplicons: Sequence[PcrAmplicon]) -> list[PcrAmplicon]:
    """Remove duplicate amplicons with identical 5'->3' sequences within a lane."""
    unique: list[PcrAmplicon] = []
    seen_seqs: set[str] = set()
    for amp in amplicons:
        if amp.sequence in seen_seqs:
            continue
        seen_seqs.add(amp.sequence)
        unique.append(amp)
    return unique


def _resolve_ladder(ladder: str | GelLadder) -> GelLadder:
    if isinstance(ladder, GelLadder):
        return ladder
    all_ladders = get_all_ladders()
    if ladder in all_ladders:
        return all_ladders[ladder]
    return BUILTIN_LADDERS["NEB 1 kb Plus"]


def _is_amplicon_nested_in(inner: PcrAmplicon, outer: PcrAmplicon) -> bool:
    """Return True if `inner` lies strictly inside `outer` on the same template/reaction."""
    if inner.length >= outer.length:
        return False
    if (
        inner.template_name != outer.template_name
        or inner.isoform_name != outer.isoform_name
        or inner.primer_set_name != outer.primer_set_name
    ):
        return False

    o_s, o_e = outer.fwd_site.bind_start, outer.rev_site.bind_end
    i_s, i_e = inner.fwd_site.bind_start, inner.rev_site.bind_end

    outer_wraps = o_e < o_s
    inner_wraps = i_e < i_s

    if not outer_wraps and not inner_wraps:
        return o_s <= i_s and i_e <= o_e

    if outer_wraps:
        # Outer covers [o_s..N] U [1..o_e]
        if not inner_wraps:
            return (i_s >= o_s) or (i_e <= o_e)
        return i_s >= o_s and i_e <= o_e

    return False


def flag_nested_amplicons(
    amplicons: Sequence[PcrAmplicon],
) -> tuple[list[PcrAmplicon], list[PcrAmplicon]]:
    """Split a reaction's amplicons into `(dominant, suppressed_larger)` products.

    When a multi-primer set produces nested products on the same template/isoform
    (where a shorter amplicon lies completely within a larger amplicon's span),
    the shorter product outcompetes the larger one in PCR. The larger product is
    returned in `suppressed_larger` with `suppressed_by` and a descriptive warning
    so it can be omitted from the gel while remaining visible and flagged in the table.
    """
    dominant: list[PcrAmplicon] = []
    suppressed: list[PcrAmplicon] = []

    for outer in amplicons:
        nested_shorter = [
            inner for inner in amplicons if inner is not outer and _is_amplicon_nested_in(inner, outer)
        ]
        if nested_shorter:
            shortest = min(nested_shorter, key=lambda a: (a.length, a.name))
            short_desc = f"{shortest.fwd_site.primer_name}/{shortest.rev_site.primer_name} ({shortest.length} bp)"
            note = f"Larger nested product (outcompeted by {short_desc}; hidden on gel)"
            warns = list(outer.warnings)
            if note not in warns:
                warns.append(note)
            flagged = PcrAmplicon(
                name=outer.name,
                sequence=outer.sequence,
                length=outer.length,
                template_name=outer.template_name,
                primer_set_name=outer.primer_set_name,
                fwd_site=outer.fwd_site,
                rev_site=outer.rev_site,
                isoform_name=outer.isoform_name,
                annotations=[a.clone() for a in outer.annotations],
                warnings=warns,
                suppressed_by=short_desc,
            )
            suppressed.append(flagged)
        else:
            dominant.append(outer)

    suppressed.sort(key=lambda a: (-a.length, a.name))
    return dominant, suppressed


def amplicons_to_gel_lanes(
    lane_specs: Sequence[tuple[str, str, Sequence[PcrAmplicon]]],
    *,
    ladder_name: str | GelLadder = "NEB 1 kb Plus",
    comigration_rel_tol: float = 0.05,
    include_ladder: bool = True,
    suppress_nested_on_gel: bool = True,
) -> list[GelLane]:
    """Convert `(lane_name, group_label, amplicons)` specs into `GelLane` objects."""
    lanes: list[GelLane] = []
    if include_ladder:
        lanes.append(build_ladder_lane(_resolve_ladder(ladder_name)))

    for lane_name, group_label, raw_amps in lane_specs:
        unique = deduplicate_amplicons(raw_amps)
        if suppress_nested_on_gel and len(unique) > 1:
            dominant, suppressed = flag_nested_amplicons(unique)
        else:
            dominant, suppressed = list(unique), []
        dominant.sort(key=lambda a: (-a.length, a.name))

        clusters: list[list[PcrAmplicon]] = []
        for amp in dominant:
            if not clusters:
                clusters.append([amp])
                continue
            ref_size = clusters[-1][0].length
            if ref_size > 0 and abs(ref_size - amp.length) / ref_size <= comigration_rel_tol:
                clusters[-1].append(amp)
            else:
                clusters.append([amp])

        # Mass-proportional stain weighting (size * count in cluster)
        sizes = [sum(a.length for a in cl) / len(cl) for cl in clusters]
        weights = [float(sum(a.length for a in cl)) for cl in clusters]
        intensities = compute_lane_band_intensities(weights)

        bands: list[GelBand] = []
        for cl, rep_size, inten in zip(clusters, sizes, intensities):
            size_str = format_size_label(rep_size)
            if len(cl) == 1:
                a = cl[0]
                label = size_str
                tooltip = (
                    f"{a.name}\n"
                    f"Size: {a.length} bp\n"
                    f"Template: {a.template_name}\n"
                    f"Primers: {a.fwd_site.primer_name} + {a.rev_site.primer_name}"
                )
                comigrating = False
            else:
                label = f"{size_str} ({len(cl)}x)"
                lines = [f"Co-migrating bands ({len(cl)} distinct products):"]
                for a in cl:
                    lines.append(
                        f"- {a.length} bp -- {a.name} ({a.fwd_site.primer_name} + {a.rev_site.primer_name})"
                    )
                tooltip = "\n".join(lines)
                comigrating = True

            bands.append(
                GelBand(
                    size=rep_size,
                    intensity=inten,
                    label=label,
                    tooltip=tooltip,
                    meta={
                        "comigrating": comigrating,
                        "amplicon_count": len(cl),
                        "amplicons": cl,
                    },
                )
            )

        lanes.append(
            GelLane(
                name=lane_name,
                bands=bands,
                is_ladder=False,
                group_label=group_label,
                note="No product" if not bands else "",
                meta={"suppressed_amplicons": suppressed} if suppressed else {},
            )
        )

    return lanes
