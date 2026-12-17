"""Core sequence, annotation, circular topology, and restriction site models."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
import difflib
import re
from typing import Literal

from ..constants import AA_TO_DEFAULT_CODON, CODON_TABLE, COMPLEMENT_MAP

TopologyType = Literal["linear", "circular"]
MoleculeType = Literal["DNA", "RNA", "AA"]
StrandednessType = Literal["single", "double"]


@dataclass
class RestrictionSite:
    """Predicted restriction endonuclease recognition and cleavage site."""

    enzyme: str
    recognition_seq: str
    site_start: int             # 1-based start of recognition site on forward strand
    site_end: int               # 1-based inclusive end of recognition site
    cut_top: int                # 1-based nucleotide index after which top strand is cleaved
    cut_bottom: int             # 1-based nucleotide index after which bottom strand is cleaved
    overhang: Literal["5'", "3'", "blunt"] = "5'"
    is_methylation_blocked: bool = False


COMMON_RESTRICTION_ENZYMES: dict[str, tuple[str, int, int, tuple[str, ...]]] = {
    "EcoRI": ("GAATTC", 1, 5, ()),
    "BamHI": ("GGATCC", 1, 5, ()),
    "HindIII": ("AAGCTT", 1, 5, ()),
    "XhoI": ("CTCGAG", 1, 5, ()),
    "NotI": ("GCGGCCGC", 2, 6, ()),
    "XbaI": ("TCTAGA", 1, 5, ("Dam",)),
    "SpeI": ("ACTAGT", 1, 5, ()),
    "PstI": ("CTGCAG", 5, 1, ()),
    "SalI": ("GTCGAC", 1, 5, ()),
    "SmaI": ("CCCGGG", 3, 3, ()),
    "EcoRV": ("GATATC", 3, 3, ()),
    "KpnI": ("GGTACC", 5, 1, ()),
    "SacI": ("GAGCTC", 5, 1, ()),
    "NcoI": ("CCATGG", 1, 5, ()),
    "NdeI": ("CATATG", 2, 4, ()),
    "NheI": ("GCTAGC", 1, 5, ()),
    "BglII": ("AGATCT", 1, 5, ()),
    "ClaI": ("ATCGAT", 2, 4, ("Dam",)),
    "ApaI": ("GGGCCC", 5, 1, ("Dcm",)),
    "AscI": ("GGCGCGCC", 2, 6, ()),
    "PacI": ("TTAATTAA", 5, 3, ()),
    "PmeI": ("GTTTAAAC", 4, 4, ()),
    "SbfI": ("CCTGCAGG", 6, 2, ()),
    "BsaI": ("GGTCTC", 7, 11, ("Dcm",)),
    "BsmBI": ("CGTCTC", 7, 11, ()),
    "BbsI": ("GAAGAC", 8, 12, ()),
    "SapI": ("GCTCTTC", 8, 11, ()),
    "AgeI": ("ACCGGT", 1, 5, ()),
    "MluI": ("ACGCGT", 1, 5, ()),
    "AvrII": ("CCTAGG", 1, 5, ()),
    "BclI": ("TGATCA", 1, 5, ("Dam",)),
    "StuI": ("AGGCCT", 3, 3, ("Dcm",)),
    "ScaI": ("AGTACT", 3, 3, ()),
    "SphI": ("GCATGC", 5, 1, ()),
    "AflII": ("CTTAAG", 1, 5, ()),
    "BstBI": ("TTCGAA", 2, 4, ()),
    "HpaI": ("GTTAAC", 3, 3, ()),
    "SnaBI": ("TACGTA", 3, 3, ()),
}

_IUPAC_REGEX_MAP: dict[str, str] = {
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


def _recognition_to_regex(recog: str) -> str:
    return "".join(_IUPAC_REGEX_MAP.get(ch, re.escape(ch)) for ch in recog.upper())


@dataclass
class SequenceAnnotation:
    """Annotation attached to a whole sequence or one or more 1-based segments (supports origin wrap-around)."""

    label: str
    start: int | None = None      # 1-based start position (None = whole sequence)
    end: int | None = None        # 1-based inclusive end position (may be < start if wrap_around=True)
    category: str = ""            # Feature type (e.g., "CDS", "Exon", "Promoter", "Primer site", ...)
    color: str = "#1565c0"
    notes: str = ""
    name: str = ""                # Full non-unique feature identifier
    strand: str | None = None     # "+", "-", or None
    segments: list[tuple[int, int]] = field(default_factory=list)
    wrap_around: bool = False     # True when feature spans across the origin of a circular sequence
    qualifiers: dict[str, list[str]] = field(default_factory=dict)
    tm: float | None = None
    gc_percent: float | None = None
    binding_region: tuple[int, int] | None = None
    tail_5prime: str = ""
    score: float | None = None
    source_track: str = ""

    def __post_init__(self) -> None:
        if not self.name and self.label:
            self.name = self.label
        if not self.label and self.name:
            self.label = self.name[:12]
        if self.strand not in ("+", "-"):
            self.strand = None

        if self.segments:
            norm_segs = [(int(s), int(e)) for s, e in self.segments]
            if any(s > e for s, e in norm_segs):
                self.wrap_around = True
            if self.wrap_around:
                self.segments = norm_segs
                self.start = norm_segs[0][0]
                self.end = norm_segs[-1][1]
            else:
                cleaned = sorted((min(s, e), max(s, e)) for s, e in norm_segs)
                self.segments = cleaned
                self.start = cleaned[0][0]
                self.end = cleaned[-1][1]
        elif self.start is not None and self.end is not None:
            s_raw, e_raw = int(self.start), int(self.end)
            if self.wrap_around or s_raw > e_raw:
                self.wrap_around = True
                self.start = s_raw
                self.end = e_raw
                self.segments = [(s_raw, e_raw)]
            else:
                s, e = min(s_raw, e_raw), max(s_raw, e_raw)
                self.start = s
                self.end = e
                self.segments = [(s, e)]

    @property
    def is_primer(self) -> bool:
        cat = self.category.strip().lower()
        return cat in ("primer site", "primer")

    def resolved_segments(self, max_len: int | None = None) -> list[tuple[int, int]]:
        """Return normalized 1-based inclusive (start, end) segments clamped to max_len if given."""
        raw = list(self.segments)
        if not raw and self.start is not None and self.end is not None:
            raw = [(self.start, self.end)]
        if not raw:
            return [(1, max_len)] if (max_len is not None and max_len > 0) else []

        expanded: list[tuple[int, int]] = []
        for s, e in raw:
            if s > e and max_len is not None and max_len > 0:
                expanded.append((max(1, s), max_len))
                expanded.append((1, min(max_len, e)))
            else:
                expanded.append((s, e))

        if not self.wrap_around:
            expanded.sort()

        out: list[tuple[int, int]] = []
        for s, e in expanded:
            s_c = max(1, s)
            e_c = min(max_len, e) if max_len is not None else e
            if s_c <= e_c:
                out.append((s_c, e_c))
        return out

    def clone(self) -> SequenceAnnotation:
        return replace(
            self,
            segments=[(int(s), int(e)) for s, e in self.segments],
            qualifiers={k: list(v) for k, v in self.qualifiers.items()},
            binding_region=(
                (int(self.binding_region[0]), int(self.binding_region[1]))
                if self.binding_region is not None
                else None
            ),
        )

    def ungapped_to_gapped_span(self, seq: list[str]) -> tuple[int, int] | None:
        """Map 1-based ungapped [start, end] coordinates to 0-based [col_start, col_end) indices."""
        if self.start is None or self.end is None:
            return (0, len(seq)) if seq else None
        if self.wrap_around or self.end < self.start:
            return (0, len(seq)) if seq else None
        if self.start < 1:
            return None

        ungapped_pos = 0
        col_start: int | None = None
        col_end: int | None = None
        for idx, ch in enumerate(seq):
            if ch not in ("-", "."):
                ungapped_pos += 1
                if ungapped_pos == self.start:
                    col_start = idx
                if ungapped_pos == self.end:
                    col_end = idx + 1
                    break
        if col_start is None:
            return None
        if col_end is None:
            col_end = len(seq)
        return (col_start, col_end)


def _flip_annotations_on_reverse(
    annotations: list[SequenceAnnotation], seq_len: int
) -> None:
    if seq_len <= 0 or not annotations:
        return
    for ann in annotations:
        if ann.strand == "+":
            ann.strand = "-"
        elif ann.strand == "-":
            ann.strand = "+"

        if ann.wrap_around and ann.start is not None and ann.end is not None:
            new_start = max(1, seq_len - ann.end + 1)
            new_end = max(1, seq_len - ann.start + 1)
            ann.start = new_start
            ann.end = new_end
            ann.segments = [(new_start, new_end)]
        elif ann.segments:
            flipped = sorted(
                (max(1, seq_len - e + 1), max(1, seq_len - s + 1))
                for s, e in ann.segments
            )
            ann.segments = flipped
            ann.start = flipped[0][0]
            ann.end = flipped[-1][1]
        elif ann.start is not None and ann.end is not None:
            old_start, old_end = ann.start, ann.end
            ann.start = max(1, seq_len - old_end + 1)
            ann.end = max(ann.start, seq_len - old_start + 1)
            ann.segments = [(ann.start, ann.end)]


@dataclass
class SequenceRecord:
    name: str
    seq: list[str]
    description: str = ""
    locked: bool = False
    notes: str = ""
    annotations: list[SequenceAnnotation] = field(default_factory=list)
    topology: TopologyType = "linear"
    molecule_type: MoleculeType = "DNA"
    strandedness: StrandednessType = "double"
    methylation: set[str] = field(default_factory=set)
    qualities: list[int] | None = None
    qualifiers: dict[str, list[str]] = field(default_factory=dict)
    _nt_backup: tuple[list[str], list[SequenceAnnotation]] | None = field(
        default=None, repr=False, compare=False
    )
    _translated_aa_snapshot: list[str] | None = field(
        default=None, repr=False, compare=False
    )
    _translated_codons: list[str] | None = field(
        default=None, repr=False, compare=False
    )
    _is_protein: bool = field(default=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if self.topology not in ("linear", "circular"):
            self.topology = "linear"
        if self.molecule_type not in ("DNA", "RNA", "AA"):
            self.molecule_type = "DNA"
        if self.molecule_type == "AA":
            self._is_protein = True
        elif self._is_protein:
            self.molecule_type = "AA"
        if self.strandedness not in ("single", "double"):
            self.strandedness = "double"

    @classmethod
    def from_str(
        cls,
        name: str,
        seq_str: str,
        description: str = "",
        locked: bool = False,
        notes: str = "",
        annotations: list[SequenceAnnotation] | None = None,
        topology: TopologyType = "linear",
        molecule_type: MoleculeType = "DNA",
        strandedness: StrandednessType = "double",
        methylation: set[str] | None = None,
        qualities: list[int] | None = None,
        qualifiers: dict[str, list[str]] | None = None,
    ) -> SequenceRecord:
        return cls(
            name=name.strip() or "Unnamed",
            seq=list(seq_str.strip().upper()),
            description=description.strip(),
            locked=locked,
            notes=notes,
            annotations=[a.clone() for a in annotations] if annotations else [],
            topology=topology,
            molecule_type=molecule_type,
            strandedness=strandedness,
            methylation=set(methylation) if methylation else set(),
            qualities=list(qualities) if qualities is not None else None,
            qualifiers={k: list(v) for k, v in qualifiers.items()} if qualifiers else {},
        )

    def clone(self, new_name: str | None = None) -> SequenceRecord:
        """Return a deep copy of the sequence record including all annotations and metadata."""
        nt_backup_copy = (
            (list(self._nt_backup[0]), [a.clone() for a in self._nt_backup[1]])
            if self._nt_backup is not None
            else None
        )
        aa_snap_copy = (
            list(self._translated_aa_snapshot)
            if self._translated_aa_snapshot is not None
            else None
        )
        codons_copy = (
            list(self._translated_codons)
            if self._translated_codons is not None
            else None
        )
        return SequenceRecord(
            name=new_name if new_name is not None else self.name,
            seq=list(self.seq),
            description=self.description,
            locked=self.locked,
            notes=self.notes,
            annotations=[a.clone() for a in self.annotations],
            topology=self.topology,
            molecule_type=self.molecule_type,
            strandedness=self.strandedness,
            methylation=set(self.methylation),
            qualities=list(self.qualities) if self.qualities is not None else None,
            qualifiers={k: list(v) for k, v in self.qualifiers.items()},
            _nt_backup=nt_backup_copy,
            _translated_aa_snapshot=aa_snap_copy,
            _translated_codons=codons_copy,
            _is_protein=self._is_protein,
        )

    @property
    def sequence_str(self) -> str:
        return "".join(self.seq)

    @property
    def ungapped_sequence_str(self) -> str:
        return "".join(ch for ch in self.seq if ch not in ("-", ".", " "))

    @property
    def ungapped_length(self) -> int:
        return sum(1 for ch in self.seq if ch not in ("-", "."))

    @property
    def is_circular(self) -> bool:
        return self.topology == "circular"

    @property
    def is_toggled_protein(self) -> bool:
        return self._is_protein or (self._nt_backup is not None) or (self.molecule_type == "AA")

    @is_toggled_protein.setter
    def is_toggled_protein(self, value: bool) -> None:
        self._is_protein = bool(value)
        if value:
            self.molecule_type = "AA"
        else:
            if self.molecule_type == "AA":
                self.molecule_type = "RNA" if "U" in self.seq else "DNA"
            self._nt_backup = None
            self._translated_aa_snapshot = None
            self._translated_codons = None

    def toggle_topology(self) -> TopologyType:
        self.topology = "circular" if self.topology == "linear" else "linear"
        return self.topology

    def __len__(self) -> int:
        return len(self.seq)

    def find_restriction_sites(
        self,
        enzymes: dict[str, tuple[str, int, int, tuple[str, ...]]] | None = None,
    ) -> list[RestrictionSite]:
        """Find restriction sites on ungapped nucleic acid sequence (supports circular wrap-around)."""
        if self.is_toggled_protein:
            return []
        clean = self.ungapped_sequence_str.upper()
        n = len(clean)
        if n == 0:
            return []

        enz_table = enzymes if enzymes is not None else COMMON_RESTRICTION_ENZYMES
        sites: list[RestrictionSite] = []

        for enz_name, (recog, top_off, bot_off, blocked_by) in enz_table.items():
            rec_len = len(recog)
            if rec_len == 0 or rec_len > n:
                continue
            search_seq = (
                clean + clean[: rec_len - 1]
                if (self.topology == "circular" and rec_len > 1)
                else clean
            )
            pattern = re.compile(f"(?=({_recognition_to_regex(recog)}))")
            is_blocked = any(m in self.methylation for m in blocked_by)
            if top_off < bot_off:
                overhang: Literal["5'", "3'", "blunt"] = "5'"
            elif top_off > bot_off:
                overhang = "3'"
            else:
                overhang = "blunt"

            for match in pattern.finditer(search_seq):
                idx0 = match.start()
                if idx0 >= n:
                    continue
                s_1 = idx0 + 1
                e_1 = ((idx0 + rec_len - 1) % n) + 1
                cut_t = ((idx0 + top_off - 1) % n) + 1 if top_off > 0 else n
                cut_b = ((idx0 + bot_off - 1) % n) + 1 if bot_off > 0 else n
                sites.append(
                    RestrictionSite(
                        enzyme=enz_name,
                        recognition_seq=recog,
                        site_start=s_1,
                        site_end=e_1,
                        cut_top=cut_t,
                        cut_bottom=cut_b,
                        overhang=overhang,
                        is_methylation_blocked=is_blocked,
                    )
                )

        sites.sort(key=lambda st: (st.site_start, st.enzyme))
        return sites

    def complement(self) -> None:
        if self.locked:
            return
        self.seq = list(self.sequence_str.translate(COMPLEMENT_MAP))

    def reverse(self) -> None:
        if self.locked:
            return
        seq_len = len(self.seq)
        self.seq = list(reversed(self.seq))
        if self.qualities is not None:
            self.qualities = list(reversed(self.qualities))
        _flip_annotations_on_reverse(self.annotations, seq_len)

    def reverse_complement(self) -> None:
        if self.locked:
            return
        seq_len = len(self.seq)
        rc = self.sequence_str.translate(COMPLEMENT_MAP)[::-1]
        self.seq = list(rc)
        if self.qualities is not None:
            self.qualities = list(reversed(self.qualities))
        _flip_annotations_on_reverse(self.annotations, seq_len)

    def translate(self, frame: int = 0) -> None:
        if self.locked:
            return
        s = self.sequence_str.replace("U", "T")[frame:]
        aa = []
        for i in range(0, len(s) - 2, 3):
            codon = s[i : i + 3]
            aa.append("-" if ("-" in codon or "." in codon) else CODON_TABLE.get(codon, "X"))
        self.seq = aa
        self.qualities = None
        self._nt_backup = None
        self._translated_aa_snapshot = None
        self._translated_codons = None
        self._is_protein = True
        self.molecule_type = "AA"

    @staticmethod
    def _codon_for_aa_char(ch: str) -> str:
        return AA_TO_DEFAULT_CODON.get(ch.upper(), "NNN")

    def _codon_tracking_active(self) -> bool:
        return (
            self._nt_backup is not None
            and self._translated_codons is not None
            and self._translated_aa_snapshot is not None
            and len(self._translated_codons) == len(self.seq)
            and self.seq == self._translated_aa_snapshot
        )

    def insert_residue(self, col: int, ch: str) -> None:
        """Insert a residue or gap at `col`, keeping toggled-protein codon mapping in sync."""
        pos = max(0, col)
        tracking = self._codon_tracking_active()
        while len(self.seq) < pos:
            self.seq.append("-")
            if tracking:
                assert self._translated_codons is not None and self._translated_aa_snapshot is not None
                self._translated_codons.append("---")
                self._translated_aa_snapshot.append("-")
        self.seq.insert(pos, ch)
        if tracking:
            assert self._translated_codons is not None and self._translated_aa_snapshot is not None
            self._translated_codons.insert(pos, self._codon_for_aa_char(ch))
            self._translated_aa_snapshot.insert(pos, ch)

    def set_residue(self, col: int, ch: str) -> None:
        """Overwrite residue at `col`, keeping toggled-protein codon mapping in sync."""
        pos = max(0, col)
        tracking = self._codon_tracking_active()
        while len(self.seq) <= pos:
            self.seq.append("-")
            if tracking:
                assert self._translated_codons is not None and self._translated_aa_snapshot is not None
                self._translated_codons.append("---")
                self._translated_aa_snapshot.append("-")
        if self.seq[pos] != ch:
            self.seq[pos] = ch
            if tracking:
                assert self._translated_codons is not None and self._translated_aa_snapshot is not None
                self._translated_codons[pos] = self._codon_for_aa_char(ch)
                self._translated_aa_snapshot[pos] = ch

    def delete_range(self, start: int, end: int) -> bool:
        """Delete slice `seq[start:end]`, keeping toggled-protein codon mapping in sync."""
        s = max(0, start)
        e = max(s, end)
        if s >= len(self.seq) or s >= e:
            return False
        tracking = self._codon_tracking_active()
        del self.seq[s:e]
        if tracking:
            assert self._translated_codons is not None and self._translated_aa_snapshot is not None
            del self._translated_codons[s:e]
            del self._translated_aa_snapshot[s:e]
        return True

    def splice_residues(self, col: int, chars: list[str], overwrite: bool = False) -> None:
        """Insert or overwrite `chars` at `col`, keeping toggled-protein codon mapping in sync."""
        if not chars:
            return
        pos = max(0, col)
        tracking = self._codon_tracking_active()
        while len(self.seq) < pos:
            self.seq.append("-")
            if tracking:
                assert self._translated_codons is not None and self._translated_aa_snapshot is not None
                self._translated_codons.append("---")
                self._translated_aa_snapshot.append("-")
        if overwrite:
            end_col = pos + len(chars)
            while len(self.seq) < end_col:
                self.seq.append("-")
                if tracking:
                    assert self._translated_codons is not None and self._translated_aa_snapshot is not None
                    self._translated_codons.append("---")
                    self._translated_aa_snapshot.append("-")
            for offset, ch in enumerate(chars):
                idx = pos + offset
                if self.seq[idx] != ch:
                    self.seq[idx] = ch
                    if tracking:
                        assert self._translated_codons is not None and self._translated_aa_snapshot is not None
                        self._translated_codons[idx] = self._codon_for_aa_char(ch)
                        self._translated_aa_snapshot[idx] = ch
        else:
            self.seq[pos:pos] = list(chars)
            if tracking:
                assert self._translated_codons is not None and self._translated_aa_snapshot is not None
                self._translated_codons[pos:pos] = [self._codon_for_aa_char(ch) for ch in chars]
                self._translated_aa_snapshot[pos:pos] = list(chars)

    def degap(self) -> int:
        """Remove all '-' and '.' gap characters, keeping toggled-protein codon mapping in sync."""
        tracking = self._codon_tracking_active()
        keep_indices = [i for i, ch in enumerate(self.seq) if ch not in ("-", ".")]
        removed = len(self.seq) - len(keep_indices)
        if removed == 0:
            return 0
        self.seq = [self.seq[i] for i in keep_indices]
        if tracking:
            assert self._translated_codons is not None and self._translated_aa_snapshot is not None
            self._translated_codons = [self._translated_codons[i] for i in keep_indices]
            self._translated_aa_snapshot = [self._translated_aa_snapshot[i] for i in keep_indices]
        return removed

    def toggle_translation(self, cursor_col: int) -> int:
        """Translate nucleic acid in place or revert toggled protein back to nucleic acid."""
        if self.locked:
            return cursor_col
        if self._is_protein and self._nt_backup is None:
            return cursor_col

        c = max(0, cursor_col)
        if self._nt_backup is None:
            orig_nt = list(self.seq)
            orig_anns = [a.clone() for a in self.annotations]
            s = self.sequence_str.replace("U", "T")
            aa: list[str] = []
            codons: list[str] = []
            for i in range(0, len(s) - 2, 3):
                raw_codon = "".join(orig_nt[i : i + 3])
                codon_t = s[i : i + 3]
                codons.append(raw_codon)
                if "-" in codon_t or "." in codon_t:
                    aa.append("-")
                else:
                    aa.append(CODON_TABLE.get(codon_t, "X"))
            self.seq = aa
            self._nt_backup = (orig_nt, orig_anns)
            self._translated_aa_snapshot = list(aa)
            self._translated_codons = codons
            self.molecule_type = "AA"
            for ann in self.annotations:
                if ann.segments:
                    mapped = [
                        ((s_pos - 1) // 3 + 1, max((s_pos - 1) // 3 + 1, (e_pos - 1) // 3 + 1))
                        for s_pos, e_pos in ann.segments
                    ]
                    ann.segments = mapped
                    ann.start = mapped[0][0]
                    ann.end = mapped[-1][1]
                elif ann.start is not None and ann.end is not None:
                    ann.start = (ann.start - 1) // 3 + 1
                    ann.end = max(ann.start, (ann.end - 1) // 3 + 1)
            codon_idx = c // 3
            return min(len(self.seq), codon_idx)
        else:
            orig_nt, orig_anns = self._nt_backup
            aa_snap = self._translated_aa_snapshot or []
            codons = self._translated_codons
            if codons is None:
                codons = ["".join(orig_nt[i : i + 3]) for i in range(0, len(orig_nt) - 2, 3)]

            rebuilt_nt: list[str] = []
            if self.seq == aa_snap and len(codons) == len(self.seq):
                for codon in codons:
                    rebuilt_nt.extend(list(codon))
            else:
                matcher = difflib.SequenceMatcher(None, aa_snap, self.seq, autojunk=False)
                for tag, i1, i2, j1, j2 in matcher.get_opcodes():
                    if tag == "equal":
                        for k in range(i1, i2):
                            if k < len(codons):
                                rebuilt_nt.extend(list(codons[k]))
                            else:
                                rebuilt_nt.extend(list(self._codon_for_aa_char(self.seq[j1 + (k - i1)])))
                    elif tag in ("insert", "replace"):
                        for aa_ch in self.seq[j1:j2]:
                            rebuilt_nt.extend(list(self._codon_for_aa_char(aa_ch)))
                    # tag == "delete": omit the deleted codons / codon gaps

            remainder = len(orig_nt) % 3
            if remainder and self.seq:
                rebuilt_nt.extend(orig_nt[-remainder:])
            self.seq = rebuilt_nt
            self.annotations = [a.clone() for a in orig_anns]
            self._nt_backup = None
            self._translated_aa_snapshot = None
            self._translated_codons = None
            self._is_protein = False
            self.molecule_type = "RNA" if "U" in self.seq else "DNA"
            return min(len(self.seq), c * 3)
