"""Pure sequence and multiple-alignment analytical algorithms."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import math

from ..constants import CODON_TABLE, COMPLEMENT_MAP
from .sequence import SequenceRecord


def compute_consensus(records: list[SequenceRecord]) -> tuple[str, list[float]]:
    if not records:
        return "", []
    n_cols = max(len(r) for r in records)
    cons_chars: list[str] = []
    freqs: list[float] = []
    for c in range(n_cols):
        residues = [
            r.seq[c].upper()
            for r in records
            if c < len(r) and r.seq[c] not in ("-", ".", " ")
        ]
        if not residues:
            cons_chars.append("-")
            freqs.append(0.0)
        else:
            top_res, count = Counter(residues).most_common(1)[0]
            cons_chars.append(top_res)
            freqs.append(count / len(residues))
    return "".join(cons_chars), freqs


def compute_shannon_entropy(records: list[SequenceRecord]) -> list[float]:
    if not records:
        return []
    n_cols = max(len(r) for r in records)
    entropies: list[float] = []
    for c in range(n_cols):
        counts = Counter(r.seq[c] for r in records if c < len(r))
        total = sum(counts.values())
        h = 0.0
        for cnt in counts.values():
            p = cnt / total
            if p > 0:
                h -= p * math.log2(p)
        entropies.append(h)
    return entropies


@dataclass
class OrfResult:
    """Candidate Open Reading Frame (ORF) detected in six-frame nucleic acid translation."""

    frame_label: str        # "+1", "+2", "+3", "-1", "-2", "-3"
    strand: str             # "+" or "-"
    start_pos: int          # 1-based start coordinate on forward strand
    end_pos: int            # 1-based end coordinate on forward strand
    nt_length: int          # Nucleotide length of the reading frame
    aa_length: int          # Amino acid length of the translated protein
    has_stop: bool          # True if terminated by an in-frame stop codon (TAA/TAG/TGA)
    nt_seq: str             # 5'->3' nucleic acid sequence of the reading frame
    aa_seq: str             # Translated amino acid sequence (excluding terminal '*')


_STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})


def find_six_frame_orfs(
    seq_str: str,
    initiation_mode: str = "ATG",
    custom_start_codon: str = "",
    min_nt_length: int = 200,
) -> list[OrfResult]:
    """Find reading frames across all 6 frames matching initiation criteria and min nt length."""
    clean_seq = "".join(
        ch for ch in seq_str.upper() if ch not in ("-", ".", " ", "\t", "\n", "\r")
    ).replace("U", "T")
    seq_len = len(clean_seq)
    if seq_len < 3:
        return []

    mode = initiation_mode.strip().lower()
    if mode == "any":
        target_start: str | None = None
    elif mode == "other":
        norm_custom = custom_start_codon.strip().upper().replace("U", "T")
        if len(norm_custom) != 3:
            raise ValueError("Custom initiation codon must be exactly 3 nucleotides.")
        target_start = norm_custom
    else:
        target_start = "ATG"

    min_len = max(3, int(min_nt_length))
    rc_seq = clean_seq.translate(COMPLEMENT_MAP)[::-1]
    results: list[OrfResult] = []

    for strand, work_seq in (("+", clean_seq), ("-", rc_seq)):
        for frame in range(3):
            frame_label = f"{strand}{frame + 1}"
            if target_start is None:
                cur_start = frame
                j = frame
                while j + 3 <= seq_len:
                    codon = work_seq[j : j + 3]
                    if codon in _STOP_CODONS:
                        end_excl = j + 3
                        nt_len = end_excl - cur_start
                        if nt_len >= min_len:
                            nt_frag = work_seq[cur_start:end_excl]
                            aa_chars = [
                                CODON_TABLE.get(work_seq[k : k + 3], "X")
                                for k in range(cur_start, j, 3)
                            ]
                            if strand == "+":
                                s_1, e_1 = cur_start + 1, end_excl
                            else:
                                s_1, e_1 = seq_len - cur_start, seq_len - end_excl + 1
                            results.append(
                                OrfResult(
                                    frame_label=frame_label,
                                    strand=strand,
                                    start_pos=s_1,
                                    end_pos=e_1,
                                    nt_length=nt_len,
                                    aa_length=len(aa_chars),
                                    has_stop=True,
                                    nt_seq=nt_frag,
                                    aa_seq="".join(aa_chars),
                                )
                            )
                        cur_start = j + 3
                    j += 3

                last_end = cur_start + ((seq_len - cur_start) // 3) * 3
                nt_len = last_end - cur_start
                if nt_len >= min_len:
                    nt_frag = work_seq[cur_start:last_end]
                    aa_chars = [
                        CODON_TABLE.get(work_seq[k : k + 3], "X")
                        for k in range(cur_start, last_end, 3)
                    ]
                    if strand == "+":
                        s_1, e_1 = cur_start + 1, last_end
                    else:
                        s_1, e_1 = seq_len - cur_start, seq_len - last_end + 1
                    results.append(
                        OrfResult(
                            frame_label=frame_label,
                            strand=strand,
                            start_pos=s_1,
                            end_pos=e_1,
                            nt_length=nt_len,
                            aa_length=len(aa_chars),
                            has_stop=False,
                            nt_seq=nt_frag,
                            aa_seq="".join(aa_chars),
                        )
                    )
            else:
                orf_start: int | None = None
                j = frame
                while j + 3 <= seq_len:
                    codon = work_seq[j : j + 3]
                    if orf_start is None:
                        if codon == target_start:
                            orf_start = j
                    else:
                        if codon in _STOP_CODONS:
                            end_excl = j + 3
                            nt_len = end_excl - orf_start
                            if nt_len >= min_len:
                                nt_frag = work_seq[orf_start:end_excl]
                                aa_chars = [
                                    CODON_TABLE.get(work_seq[k : k + 3], "X")
                                    for k in range(orf_start, j, 3)
                                ]
                                if strand == "+":
                                    s_1, e_1 = orf_start + 1, end_excl
                                else:
                                    s_1, e_1 = seq_len - orf_start, seq_len - end_excl + 1
                                results.append(
                                    OrfResult(
                                        frame_label=frame_label,
                                        strand=strand,
                                        start_pos=s_1,
                                        end_pos=e_1,
                                        nt_length=nt_len,
                                        aa_length=len(aa_chars),
                                        has_stop=True,
                                        nt_seq=nt_frag,
                                        aa_seq="".join(aa_chars),
                                    )
                                )
                            orf_start = None
                    j += 3

                if orf_start is not None:
                    last_end = orf_start + ((seq_len - orf_start) // 3) * 3
                    nt_len = last_end - orf_start
                    if nt_len >= min_len:
                        nt_frag = work_seq[orf_start:last_end]
                        aa_chars = [
                            CODON_TABLE.get(work_seq[k : k + 3], "X")
                            for k in range(orf_start, last_end, 3)
                        ]
                        if strand == "+":
                            s_1, e_1 = orf_start + 1, last_end
                        else:
                            s_1, e_1 = seq_len - orf_start, seq_len - last_end + 1
                        results.append(
                            OrfResult(
                                frame_label=frame_label,
                                strand=strand,
                                start_pos=s_1,
                                end_pos=e_1,
                                nt_length=nt_len,
                                aa_length=len(aa_chars),
                                has_stop=False,
                                nt_seq=nt_frag,
                                aa_seq="".join(aa_chars),
                            )
                        )

    results.sort(key=lambda r: (-r.nt_length, r.frame_label, r.start_pos))
    return results


@dataclass
class AnnotatedTranslationTrack:
    """Amino acid translation mapped onto 0-based nucleotide positions for an annotated CDS/ORF."""

    ann_index: int
    label: str
    color: str
    strand: str
    aa_by_pos: dict[int, str]
    start_0: int
    end_0: int


def compute_annotated_translations(
    record: SequenceRecord,
    hidden_indices: set[int] | None = None,
) -> list[AnnotatedTranslationTrack]:
    """Compute amino acid translation tracks for annotated CDS / ORF features on a nucleic sequence.

    Each translated amino acid is placed at the 0-based index of the middle nucleotide
    of its codon (handling multi-exon spliced coordinates and reverse-strand complements).
    """
    if record.is_toggled_protein:
        return []
    seq_chars = [ch.upper() for ch in record.seq]
    n = len(seq_chars)
    if n < 3 or not record.annotations:
        return []

    hidden = hidden_indices or set()
    tracks: list[AnnotatedTranslationTrack] = []
    coding_cats = {
        "cds",
        "orf",
        "coding",
        "coding_sequence",
        "mat_peptide",
        "sig_peptide",
        "propeptide",
        "transit_peptide",
    }

    for idx, ann in enumerate(record.annotations):
        if idx in hidden:
            continue
        cat = (ann.category or "").strip().lower()
        quals = getattr(ann, "qualifiers", None) or {}
        has_trans_qual = any(k.lower() == "translation" for k in quals)
        if not (
            cat in coding_cats
            or "cds" in cat
            or "orf" in cat
            or has_trans_qual
        ):
            continue
        segs = ann.resolved_segments(n)
        if not segs:
            continue
        strand = "-" if ann.strand == "-" else "+"

        # Build ordered 0-based nucleotide positions (skipping gaps)
        if strand == "-":
            raw_positions = [
                p
                for s_1, e_1 in reversed(segs)
                for p in range(min(n - 1, e_1 - 1), max(0, s_1 - 1) - 1, -1)
            ]
        else:
            raw_positions = [
                p
                for s_1, e_1 in segs
                for p in range(max(0, s_1 - 1), min(n, e_1))
            ]

        exon_positions = [p for p in raw_positions if seq_chars[p] not in ("-", ".", " ")]
        codon_start_offset = 0
        cs_vals = quals.get("codon_start") or quals.get("CODON_START")
        if cs_vals:
            try:
                cs_int = int(str(cs_vals[0]).strip())
                if cs_int in (1, 2, 3):
                    codon_start_offset = cs_int - 1
            except ValueError:
                pass
        if codon_start_offset > 0:
            exon_positions = exon_positions[codon_start_offset:]
        if len(exon_positions) < 3:
            continue

        aa_by_pos: dict[int, str] = {}
        for k in range(0, len(exon_positions) - 2, 3):
            p0, p1, p2 = exon_positions[k], exon_positions[k + 1], exon_positions[k + 2]
            codon = seq_chars[p0] + seq_chars[p1] + seq_chars[p2]
            if strand == "-":
                codon = codon.translate(COMPLEMENT_MAP)
            codon = codon.replace("U", "T")
            aa = CODON_TABLE.get(codon, "X")
            aa_by_pos[p1] = aa

        if aa_by_pos:
            tracks.append(
                AnnotatedTranslationTrack(
                    ann_index=idx,
                    label=ann.label or ann.name or f"{ann.category}_{idx + 1}",
                    color=ann.color or "#1565c0",
                    strand=strand,
                    aa_by_pos=aa_by_pos,
                    start_0=min(aa_by_pos.keys()),
                    end_0=max(aa_by_pos.keys()),
                )
            )
    return tracks


def identity_gradient_bin(col_freq: float, threshold: float, num_bins: int = 4) -> int:
    """Map a column's identity fraction (0..1) into a discrete bin [0, num_bins - 1].

    Returns -1 when `col_freq < threshold` (below shading cutoff).
    """
    if num_bins <= 0 or col_freq < threshold:
        return -1
    if threshold >= 1.0 or col_freq >= 1.0:
        return num_bins - 1
    span = max(1e-9, 1.0 - threshold)
    frac = max(0.0, min(1.0, (col_freq - threshold) / span))
    return min(num_bins - 1, int(frac * num_bins))


# Livingstone & Barton (1993) CABIOS 9(6):745-756 / Jalview AMAS 10 physicochemical properties:
# Bit order: Hydrophobic, Polar, Small, Proline, Tiny, Aliphatic, Aromatic, Positive, Negative, Charged
_AMAS_PROPERTIES: dict[str, int] = {
    "A": 0b0000100101,  # Hydrophobic, Small, Tiny
    "C": 0b0000100101,  # Hydrophobic, Small, Tiny
    "D": 0b1100000110,  # Polar, Small, Negative, Charged
    "E": 0b1100000010,  # Polar, Negative, Charged
    "F": 0b0001000001,  # Hydrophobic, Aromatic
    "G": 0b0000100101,  # Hydrophobic, Small, Tiny
    "H": 0b1011000011,  # Hydrophobic, Polar, Aromatic, Positive, Charged
    "I": 0b0000010001,  # Hydrophobic, Aliphatic
    "K": 0b1010000011,  # Hydrophobic, Polar, Positive, Charged
    "L": 0b0000010001,  # Hydrophobic, Aliphatic
    "M": 0b0000000001,  # Hydrophobic
    "N": 0b0000000110,  # Polar, Small
    "P": 0b0000001100,  # Small, Proline
    "Q": 0b0000000010,  # Polar
    "R": 0b1010000010,  # Polar, Positive, Charged
    "S": 0b0000100110,  # Polar, Small, Tiny
    "T": 0b0000000111,  # Hydrophobic, Polar, Small
    "V": 0b0000010101,  # Hydrophobic, Small, Aliphatic
    "W": 0b0001000011,  # Hydrophobic, Polar, Aromatic
    "Y": 0b0001000011,  # Hydrophobic, Polar, Aromatic
}
_AMAS_ALL_BITS = (1 << 10) - 1


def compute_conservation_scores(records: list[SequenceRecord]) -> list[int]:
    """Compute per-column Livingstone & Barton (1993) / Jalview AMAS conservation scores (0..11).

    * `11` (`*` in Jalview): 100% residue identity with no gaps.
    * `10` (`+` in Jalview): All 10 physicochemical properties conserved (or identical non-gap
      residues with gaps present).
    * `0..9`: Number of conserved physicochemical properties across non-gap residues in the column.
    """
    if not records:
        return []
    n_cols = max(len(r) for r in records)
    scores: list[int] = []

    for c in range(n_cols):
        residues: list[str] = []
        has_gap = False
        for r in records:
            ch = r.seq[c].upper() if c < len(r) else "-"
            if ch in ("-", ".", " "):
                has_gap = True
            else:
                residues.append(ch)

        if not residues:
            scores.append(0)
            continue

        unique = set(residues)
        if len(unique) == 1:
            scores.append(10 if has_gap else 11)
            continue

        # Ignore ambiguous/non-standard residues (e.g. X, B, Z, *) when evaluating properties
        known = {aa for aa in unique if aa in _AMAS_PROPERTIES}
        if not known:
            scores.append(0)
            continue

        all_have = _AMAS_ALL_BITS
        any_have = 0
        for aa in known:
            mask = _AMAS_PROPERTIES[aa]
            all_have &= mask
            any_have |= mask

        # A property is conserved if every residue has it (all_have) or none has it (~any_have)
        conserved_mask = (all_have | (~any_have)) & _AMAS_ALL_BITS
        conserved_count = conserved_mask.bit_count()
        if has_gap:
            conserved_count = min(9, conserved_count)
        scores.append(conserved_count)

    return scores


_NUC_BASES = set("ACGTUNRYWSMKBDHV")
_UNAMBIGUOUS_AA = set("EFILPQ*")


def infer_sequence_type(records: list[SequenceRecord]) -> str:
    """Infer whether `records` represent `"DNA"` or `"AA"` (protein) sequences.

    Honors explicit `molecule_type` metadata when present (`"PROTEIN"`/`"AA"` vs `"DNA"`/`"RNA"`),
    and otherwise inspects ungapped residue composition.
    """
    if not records:
        return "DNA"

    for rec in records:
        mt = (getattr(rec, "molecule_type", "") or "").strip().upper()
        if mt in ("PROTEIN", "AA", "PEPTIDE"):
            return "AA"

    total = 0
    nuc_like = 0
    for rec in records[:25]:
        for ch in rec.seq[:1000]:
            up = ch.upper()
            if up.isspace() or up in ("-", "."):
                continue
            if up in _UNAMBIGUOUS_AA:
                return "AA"
            total += 1
            if up in _NUC_BASES:
                nuc_like += 1

    if total == 0:
        return "DNA"
    return "DNA" if (nuc_like / total) >= 0.85 else "AA"
