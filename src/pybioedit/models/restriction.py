"""Pure-Python restriction enzyme catalog, scanner, category filter, and digest calculator.

Designed as a reusable core module with zero GUI dependencies for Plasmid Maps,
Sequence Editor, and Restriction Digest / Gel Visualization.
"""

from __future__ import annotations

from dataclasses import dataclass
import importlib.util
import re
from typing import Iterable, Literal

from .sequence import RestrictionSite, SequenceRecord

OverhangType = Literal["5'", "3'", "blunt"]
EnzymeCategory = Literal[
    "all",
    "unique",
    "less_than_n",
    "large",
    "6_base",
    "5_base",
    "4_base",
    "type_iis",
    "degenerate",
    "non_cutters",
]

ENZYME_CATEGORY_LABELS: dict[str, str] = {
    "all": "All",
    "unique": "Unique (1 cut)",
    "less_than_n": "Cuts < N times",
    "large": "Large recognition sites (>6 non-N nt)",
    "6_base": "6-base cutters (6 non-N nt)",
    "5_base": "5-base cutters (5 non-N nt)",
    "4_base": "4-base cutters (4 non-N nt)",
    "type_iis": "Type IIS restriction enzymes",
    "degenerate": "Degenerate recognition sites",
    "non_cutters": "Non-cutters (0 cuts — table only)",
}

_IUPAC_COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)

_IUPAC_REGEX: dict[str, str] = {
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

HAS_BIOPYTHON_RESTRICTION: bool = (
    importlib.util.find_spec("Bio") is not None
    and importlib.util.find_spec("Bio.Restriction") is not None
)


def revcomp_iupac(seq: str) -> str:
    """Return the reverse complement of an uppercase IUPAC DNA motif."""
    return seq.upper().translate(_IUPAC_COMPLEMENT)[::-1]


def iupac_to_regex(motif: str) -> str:
    """Convert an IUPAC recognition sequence into a regex pattern string."""
    return "".join(_IUPAC_REGEX.get(ch, re.escape(ch)) for ch in motif.upper())


@dataclass(frozen=True)
class RestrictionEnzyme:
    """Metadata for a single restriction endonuclease."""

    name: str
    recognition_seq: str
    cut_top: int
    cut_bottom: int
    methylation_sensitive: tuple[str, ...] = ()
    commercial: bool = True
    isoschizomers: tuple[str, ...] = ()

    @property
    def overhang(self) -> OverhangType:
        if self.cut_top < self.cut_bottom:
            return "5'"
        if self.cut_top > self.cut_bottom:
            return "3'"
        return "blunt"

    @property
    def effective_site_len(self) -> int:
        """Count only non-N bases (ACGT and partial IUPAC ambiguity codes)."""
        return sum(1 for ch in self.recognition_seq.upper() if ch != "N")

    @property
    def is_degenerate(self) -> bool:
        """True if recognition sequence contains any IUPAC ambiguity character."""
        return any(ch not in ("A", "C", "G", "T") for ch in self.recognition_seq.upper())

    @property
    def is_type_iis(self) -> bool:
        """True if either strand cleavage falls outside the recognition motif."""
        n = len(self.recognition_seq)
        return (
            self.cut_top < 0
            or self.cut_top > n
            or self.cut_bottom < 0
            or self.cut_bottom > n
        )

    @property
    def is_palindromic(self) -> bool:
        s = self.recognition_seq.upper()
        return s == revcomp_iupac(s)

    @property
    def cut_signature(self) -> tuple[str, int, int]:
        """Canonical (recognition_seq, cut_top, cut_bottom) key for true isoschizomer grouping."""
        s = self.recognition_seq.upper()
        rc = revcomp_iupac(s)
        n = len(s)
        if rc < s:
            # Flip cut offsets into reverse-complement orientation
            return (rc, n - self.cut_bottom, n - self.cut_top)
        return (s, self.cut_top, self.cut_bottom)

    @property
    def formatted_site(self) -> str:
        """Human-readable recognition motif with cut indicator."""
        s = self.recognition_seq.upper()
        n = len(s)
        if self.is_type_iis:
            top_rel = self.cut_top - n
            bot_rel = self.cut_bottom - n
            return f"{s}({top_rel}/{bot_rel})"
        if 0 <= self.cut_top <= n:
            return f"{s[:self.cut_top]}^{s[self.cut_top:]}"
        return s


@dataclass
class EnzymeScanResult:
    """Result of scanning a SequenceRecord with a catalog of restriction enzymes."""

    enzymes: dict[str, RestrictionEnzyme]
    sites_by_enzyme: dict[str, list[RestrictionSite]]
    cut_counts: dict[str, int]
    non_cutters: list[str]

    @property
    def all_sites(self) -> list[RestrictionSite]:
        out: list[RestrictionSite] = []
        for sites in self.sites_by_enzyme.values():
            out.extend(sites)
        out.sort(key=lambda st: (st.cut_top, st.enzyme))
        return out


@dataclass(frozen=True)
class DigestFragment:
    """Single DNA fragment produced by an in-silico restriction digest."""

    start_bp: int
    end_bp: int
    length_bp: int
    left_enzyme: str
    right_enzyme: str
    left_overhang: OverhangType | Literal["end"]
    right_overhang: OverhangType | Literal["end"]


# Curated catalog: (name, site, cut_top, cut_bottom, methylation_tuple, commercial)
# Includes major NEB/commercial prototypes across 4-bp, 5-bp, 6-bp, >6-bp, degenerate,
# Type IIS (Golden Gate), plus common commercial & non-commercial isoschizomers.
_RAW_BUILTIN_ENZYMES: tuple[tuple[str, str, int, int, tuple[str, ...], bool], ...] = (
    # --- Large recognition sites (>6 non-N nt) ---
    ("NotI", "GCGGCCGC", 2, 6, ("CpG",), True),
    ("AscI", "GGCGCGCC", 2, 6, ("CpG",), True),
    ("PacI", "TTAATTAA", 5, 3, (), True),
    ("PmeI", "GTTTAAAC", 4, 4, (), True),
    ("SbfI", "CCTGCAGG", 6, 2, (), True),
    ("FseI", "GGCCGGCC", 6, 2, ("CpG",), True),
    ("SgfI", "GCGATCGC", 5, 3, ("CpG",), True),
    ("AsiSI", "GCGATCGC", 5, 3, ("CpG",), True),
    ("SrfI", "GCCCGGGC", 4, 4, ("CpG",), True),
    ("SwaI", "ATTTAAAT", 4, 4, (), True),
    ("SfiI", "GGCCNNNNNGGCC", 8, 5, ("Dcm",), True),
    ("SgrAI", "CRCCGGYG", 2, 6, ("CpG",), True),
    ("BbvCI", "CCTCAGC", 2, 5, (), True),
    ("PpuMI", "RGGWCCY", 2, 5, ("Dcm",), True),
    ("RsrII", "CGGWCCG", 2, 5, ("CpG",), True),
    ("SexAI", "ACCWGGT", 1, 6, ("Dcm",), True),
    ("AleI", "CACNNNNGTG", 5, 5, (), True),
    ("SapI", "GCTCTTC", 8, 11, (), True),
    ("LguI", "GCTCTTC", 8, 11, (), True),
    ("PaqCI", "CACCTGC", 11, 15, (), True),
    ("AarI", "CACCTGC", 11, 15, (), True),
    ("CciNI", "GCGGCCGC", 2, 6, ("CpG",), False),

    # --- Standard 6-base cutters (non-degenerate) ---
    ("EcoRI", "GAATTC", 1, 5, (), True),
    ("BamHI", "GGATCC", 1, 5, (), True),
    ("HindIII", "AAGCTT", 1, 5, (), True),
    ("XhoI", "CTCGAG", 1, 5, ("CpG",), True),
    ("XbaI", "TCTAGA", 1, 5, ("Dam",), True),
    ("SpeI", "ACTAGT", 1, 5, (), True),
    ("PstI", "CTGCAG", 5, 1, (), True),
    ("SalI", "GTCGAC", 1, 5, ("CpG",), True),
    ("SmaI", "CCCGGG", 3, 3, ("CpG",), True),
    ("XmaI", "CCCGGG", 1, 5, ("CpG",), True),
    ("Cfr9I", "CCCGGG", 1, 5, ("CpG",), True),
    ("EcoRV", "GATATC", 3, 3, (), True),
    ("KpnI", "GGTACC", 5, 1, (), True),
    ("Acc65I", "GGTACC", 1, 5, ("Dcm",), True),
    ("Asp718I", "GGTACC", 1, 5, ("Dcm",), False),
    ("SacI", "GAGCTC", 5, 1, (), True),
    ("Eco53kI", "GAGCTC", 3, 3, (), True),
    ("SacII", "CCGCGG", 4, 2, ("CpG",), True),
    ("NcoI", "CCATGG", 1, 5, (), True),
    ("NdeI", "CATATG", 2, 4, (), True),
    ("NheI", "GCTAGC", 1, 5, (), True),
    ("BmtI", "GCTAGC", 5, 1, (), True),
    ("BglII", "AGATCT", 1, 5, (), True),
    ("ClaI", "ATCGAT", 2, 4, ("Dam", "CpG"), True),
    ("BspDI", "ATCGAT", 2, 4, ("Dam", "CpG"), True),
    ("ApaI", "GGGCCC", 5, 1, ("Dcm",), True),
    ("PspOMI", "GGGCCC", 1, 5, ("Dcm",), True),
    ("AgeI", "ACCGGT", 1, 5, ("CpG",), True),
    ("BshTI", "ACCGGT", 1, 5, ("CpG",), True),
    ("MluI", "ACGCGT", 1, 5, ("CpG",), True),
    ("AvrII", "CCTAGG", 1, 5, (), True),
    ("BclI", "TGATCA", 1, 5, ("Dam",), True),
    ("StuI", "AGGCCT", 3, 3, ("Dcm",), True),
    ("ScaI", "AGTACT", 3, 3, (), True),
    ("SphI", "GCATGC", 5, 1, (), True),
    ("AflII", "CTTAAG", 1, 5, (), True),
    ("BspTI", "CTTAAG", 1, 5, (), True),
    ("BstBI", "TTCGAA", 2, 4, ("CpG",), True),
    ("AsuII", "TTCGAA", 2, 4, ("CpG",), False),
    ("HpaI", "GTTAAC", 3, 3, (), True),
    ("SnaBI", "TACGTA", 3, 3, ("CpG",), True),
    ("AatII", "GACGTC", 5, 1, ("CpG",), True),
    ("ZraI", "GACGTC", 3, 3, ("CpG",), True),
    ("AfeI", "AGCGCT", 3, 3, ("CpG",), True),
    ("ApaLI", "GTGCAC", 1, 5, (), True),
    ("BsiWI", "CGTACG", 1, 5, ("CpG",), True),
    ("BspEI", "TCCGGA", 1, 5, ("Dam", "CpG"), True),
    ("Kpn2I", "TCCGGA", 1, 5, ("Dam", "CpG"), True),
    ("BspMII", "TCCGGA", 1, 5, ("Dam", "CpG"), False),
    ("BspHI", "TCATGA", 1, 5, ("Dam",), True),
    ("BsrGI", "TGTACA", 1, 5, (), True),
    ("Bsp1407I", "TGTACA", 1, 5, (), True),
    ("BssHII", "GCGCGC", 1, 5, ("CpG",), True),
    ("BstZ17I", "GTATAC", 3, 3, (), True),
    ("DraI", "TTTAAA", 3, 3, (), True),
    ("EagI", "CGGCCG", 1, 5, ("CpG",), True),
    ("FspI", "TGCGCA", 3, 3, ("CpG",), True),
    ("KasI", "GGCGCC", 1, 5, ("CpG",), True),
    ("NarI", "GGCGCC", 2, 4, ("CpG",), True),
    ("SfoI", "GGCGCC", 3, 3, ("CpG",), True),
    ("PluTI", "GGCGCC", 5, 1, ("CpG",), True),
    ("MfeI", "CAATTG", 1, 5, (), True),
    ("MscI", "TGGCCA", 3, 3, ("Dcm",), True),
    ("NaeI", "GCCGGC", 3, 3, ("CpG",), True),
    ("NgoMIV", "GCCGGC", 1, 5, ("CpG",), True),
    ("NruI", "TCGCGA", 3, 3, ("CpG",), True),
    ("NsiI", "ATGCAT", 5, 1, (), True),
    ("PciI", "ACATGT", 1, 5, (), True),
    ("PmlI", "CACGTG", 3, 3, ("CpG",), True),
    ("PsiI", "TTATAA", 3, 3, (), True),
    ("PvuI", "CGATCG", 4, 2, ("CpG",), True),
    ("PvuII", "CAGCTG", 3, 3, (), True),
    ("SspI", "AATATT", 3, 3, (), True),
    ("BglI", "GCCNNNNNGGC", 7, 4, ("CpG",), True),
    ("BstXI", "CCANNNNNNTGG", 8, 4, ("Dcm",), True),
    ("DraIII", "CACNNNGTG", 6, 3, (), True),
    ("AlwNI", "CAGNNNCTG", 6, 3, ("Dcm",), True),
    ("BstAPI", "GCANNNNNTGC", 7, 4, (), True),
    ("PflMI", "CCANNNNNTGG", 7, 4, ("Dcm",), True),
    ("BstEII", "GGTNACC", 1, 6, (), True),
    ("Bsu36I", "CCTNAGG", 2, 5, (), True),
    ("XcmI", "CCANNNNNNNNNTGG", 8, 7, (), True),

    # --- 6-base cutters (degenerate) ---
    ("AccI", "GTMKAC", 2, 4, (), True),
    ("AflIII", "ACRYGT", 1, 5, (), True),
    ("ApoI", "RAATTY", 1, 5, (), True),
    ("AvaI", "CYCGRG", 1, 5, ("CpG",), True),
    ("BsoBI", "CYCGRG", 1, 5, (), True),
    ("BanI", "GGYRCC", 1, 5, (), True),
    ("BanII", "GRGCYC", 5, 1, (), True),
    ("BsaHI", "GRCGYC", 2, 4, ("CpG",), True),
    ("BsaWI", "WCCGGW", 1, 5, (), True),
    ("Bsp1286I", "GDGCHC", 5, 1, (), True),
    ("BstYI", "RGATCY", 1, 5, (), True),
    ("EcoO109I", "RGGNCCY", 2, 5, ("Dcm",), True),
    ("HaeII", "RGCGCY", 5, 1, ("CpG",), True),
    ("HincII", "GTYRAC", 3, 3, (), True),
    ("PspXI", "VCTCGAGB", 2, 6, ("CpG",), True),
    ("StyI", "CCWWGG", 1, 5, (), True),
    ("XmnI", "GAANNNNTTC", 5, 5, (), True),

    # --- 5-base cutters ---
    ("AvaII", "GGWCC", 1, 4, ("Dcm",), True),
    ("BstNI", "CCWGG", 2, 3, (), True),
    ("EcoRII", "CCWGG", 0, 5, ("Dcm",), True),
    ("NciI", "CCSGG", 2, 3, (), True),
    ("Tsp45I", "GTSAC", 0, 5, (), True),
    ("TspRI", "NNCASTGNN", 9, 0, (), True),
    ("HgaI", "GACGC", 10, 15, ("CpG",), True),
    ("FokI", "GGATG", 14, 18, (), True),
    ("BbvI", "GCAGC", 13, 17, (), True),
    ("BsmAI", "GTCTC", 6, 10, (), True),
    ("BcoDI", "GTCTC", 6, 10, (), True),
    ("MboII", "GAAGA", 13, 12, ("Dam",), True),
    ("HphI", "GGTGA", 13, 12, ("Dam",), True),
    ("AlwI", "GGATC", 9, 10, ("Dam",), True),
    ("BccI", "CCATC", 9, 10, (), True),
    ("BceAI", "ACGGC", 17, 19, ("CpG",), True),
    ("FauI", "CCCGC", 9, 11, ("CpG",), True),
    ("MlyI", "GAGTC", 10, 10, (), True),
    ("PleI", "GAGTC", 9, 10, (), True),
    ("SfaNI", "GCATC", 10, 14, (), True),

    # --- Type IIS (6-bp recognition) ---
    ("BsaI", "GGTCTC", 7, 11, ("Dcm",), True),
    ("Eco31I", "GGTCTC", 7, 11, ("Dcm",), True),
    ("BsmBI", "CGTCTC", 7, 11, ("CpG",), True),
    ("Esp3I", "CGTCTC", 7, 11, ("CpG",), True),
    ("BbsI", "GAAGAC", 8, 12, (), True),
    ("BpiI", "GAAGAC", 8, 12, (), True),
    ("BfuAI", "ACCTGC", 10, 14, (), True),
    ("BspMI", "ACCTGC", 10, 14, (), True),
    ("BtgZI", "GCGATG", 16, 20, ("CpG",), True),
    ("BsmFI", "GGGAC", 15, 19, ("Dcm",), True),
    ("EarI", "CTCTTC", 7, 10, (), True),
    ("BseRI", "GAGGAG", 16, 14, (), True),
    ("BsgI", "GTGCAG", 22, 20, (), True),
    ("BspQI", "GCTCTTC", 8, 11, (), True),

    # --- 4-base cutters (4 non-N nt) ---
    ("AluI", "AGCT", 2, 2, (), True),
    ("HaeIII", "GGCC", 2, 2, (), True),
    ("HpaII", "CCGG", 1, 3, ("CpG",), True),
    ("MspI", "CCGG", 1, 3, (), True),
    ("TaqI", "TCGA", 1, 3, ("Dam",), True),
    ("MseI", "TTAA", 1, 3, (), True),
    ("Tru1I", "TTAA", 1, 3, (), True),
    ("RsaI", "GTAC", 2, 2, (), True),
    ("CviQI", "GTAC", 1, 3, (), True),
    ("HhaI", "GCGC", 3, 1, ("CpG",), True),
    ("HinP1I", "GCGC", 1, 3, ("CpG",), True),
    ("Sau3AI", "GATC", 0, 4, (), True),
    ("MboI", "GATC", 0, 4, ("Dam",), True),
    ("DpnII", "GATC", 0, 4, ("Dam",), True),
    ("DpnI", "GATC", 2, 2, (), True),
    ("NlaIII", "CATG", 4, 0, (), True),
    ("FatI", "CATG", 0, 4, (), True),
    ("BfaI", "CTAG", 1, 3, (), True),
    ("HpyCH4IV", "ACGT", 1, 3, ("CpG",), True),
    ("HpyCH4V", "TGCA", 2, 2, (), True),
    ("BstUI", "CGCG", 2, 2, ("CpG",), True),
    ("AciI", "CCGC", 1, 3, ("CpG",), True),
    ("Tsp509I", "AATT", 0, 4, (), True),
    ("MnlI", "CCTC", 11, 10, (), True),
    ("DdeI", "CTNAG", 1, 4, (), True),
    ("HinfI", "GANTC", 1, 4, (), True),
    ("ScrFI", "CCNGG", 2, 3, ("Dcm",), True),
    ("BsaJI", "CCNNGG", 1, 5, (), True),
)

# Preferred canonical prototypes when deduplicating commercial isoschizomers
_PREFERRED_PROTOTYPES: tuple[str, ...] = (
    "EcoRI", "BamHI", "HindIII", "XhoI", "XbaI", "SpeI", "PstI", "SalI",
    "SmaI", "XmaI", "EcoRV", "KpnI", "Acc65I", "SacI", "SacII", "NcoI",
    "NdeI", "NheI", "BglII", "ClaI", "ApaI", "AgeI", "MluI", "AvrII",
    "BclI", "StuI", "ScaI", "SphI", "AflII", "BstBI", "HpaI", "SnaBI",
    "NotI", "AscI", "PacI", "PmeI", "SbfI", "SfiI", "SgfI",
    "BsaI", "BsmBI", "BbsI", "SapI", "PaqCI", "BfuAI", "BsmAI",
    "BspEI", "BsrGI", "AvaI", "MseI", "Sau3AI", "MspI",
)
_PROTOTYPE_PRIORITY: dict[str, int] = {
    name.lower(): idx for idx, name in enumerate(_PREFERRED_PROTOTYPES)
}

BUILTIN_RESTRICTION_ENZYMES: dict[str, RestrictionEnzyme] = {
    name: RestrictionEnzyme(
        name=name,
        recognition_seq=site.upper(),
        cut_top=ct,
        cut_bottom=cb,
        methylation_sensitive=meth,
        commercial=comm,
    )
    for name, site, ct, cb, meth, comm in _RAW_BUILTIN_ENZYMES
}


def _load_biopython_enzymes() -> dict[str, RestrictionEnzyme]:
    """Load additional restriction enzymes from Bio.Restriction if installed."""
    if not HAS_BIOPYTHON_RESTRICTION:
        return {}
    out: dict[str, RestrictionEnzyme] = {}
    try:
        from Bio import Restriction

        for enz_cls in Restriction.AllEnzymes:
            name = str(enz_cls)
            site = str(getattr(enz_cls, "site", "") or "").upper()
            if not site:
                continue
            fst5 = getattr(enz_cls, "fst5", None)
            fst3 = getattr(enz_cls, "fst3", None)
            if fst5 is None or fst3 is None:
                continue
            cut_top = int(fst5)
            # In Biopython, fst3 is offset from 3' end of site on bottom strand (negative = left of 3' end)
            cut_bottom = len(site) + int(fst3)
            is_comm = bool(enz_cls.is_comm()) if hasattr(enz_cls, "is_comm") else False
            out[name] = RestrictionEnzyme(
                name=name,
                recognition_seq=site,
                cut_top=cut_top,
                cut_bottom=cut_bottom,
                methylation_sensitive=(),
                commercial=is_comm,
            )
    except Exception:
        return {}
    return out


def deduplicate_enzymes(
    enzymes: dict[str, RestrictionEnzyme],
) -> dict[str, RestrictionEnzyme]:
    """Deduplicate true isoschizomers (same recognition site & cut positions).

    Priority order:
      1. Commercially available enzymes (`commercial=True`)
      2. Curated preferred prototype name
      3. Shorter name, then alphabetical
    The chosen representative stores all merged isoschizomer names in `.isoschizomers`.
    """
    groups: dict[tuple[str, int, int], list[RestrictionEnzyme]] = {}
    for enz in enzymes.values():
        groups.setdefault(enz.cut_signature, []).append(enz)

    result: dict[str, RestrictionEnzyme] = {}
    for _sig, members in groups.items():
        members.sort(
            key=lambda e: (
                0 if e.commercial else 1,
                _PROTOTYPE_PRIORITY.get(e.name.lower(), 10000),
                len(e.name),
                e.name.lower(),
            )
        )
        rep = members[0]
        others = tuple(sorted({m.name for m in members[1:]} | set(rep.isoschizomers)))
        result[rep.name] = RestrictionEnzyme(
            name=rep.name,
            recognition_seq=rep.recognition_seq,
            cut_top=rep.cut_top,
            cut_bottom=rep.cut_bottom,
            methylation_sensitive=rep.methylation_sensitive,
            commercial=rep.commercial,
            isoschizomers=others,
        )
    return result


def get_enzyme_catalog(
    deduplicate_isoschizomers: bool = True,
    use_biopython: bool = True,
) -> dict[str, RestrictionEnzyme]:
    """Return the available restriction enzyme catalog, optionally deduplicated."""
    catalog: dict[str, RestrictionEnzyme] = {}
    if use_biopython and HAS_BIOPYTHON_RESTRICTION:
        catalog.update(_load_biopython_enzymes())
    # Curated built-ins take precedence for methylation & commercial metadata
    catalog.update(BUILTIN_RESTRICTION_ENZYMES)
    if deduplicate_isoschizomers:
        return deduplicate_enzymes(catalog)
    return catalog


def scan_restriction_enzymes(
    record: SequenceRecord,
    enzymes: dict[str, RestrictionEnzyme] | None = None,
    deduplicate_isoschizomers: bool = True,
    use_biopython: bool = False,
) -> EnzymeScanResult:
    """Scan `record` for all restriction sites across `enzymes` (handling circular wrap-around & Type IIS)."""
    catalog = (
        dict(enzymes)
        if enzymes is not None
        else get_enzyme_catalog(
            deduplicate_isoschizomers=deduplicate_isoschizomers,
            use_biopython=use_biopython,
        )
    )
    sites_by_enzyme: dict[str, list[RestrictionSite]] = {name: [] for name in catalog}
    cut_counts: dict[str, int] = {name: 0 for name in catalog}

    if record.is_toggled_protein:
        return EnzymeScanResult(
            enzymes=catalog,
            sites_by_enzyme=sites_by_enzyme,
            cut_counts=cut_counts,
            non_cutters=sorted(catalog.keys()),
        )

    clean_seq = record.ungapped_sequence_str.upper()
    n = len(clean_seq)
    if n == 0:
        return EnzymeScanResult(
            enzymes=catalog,
            sites_by_enzyme=sites_by_enzyme,
            cut_counts=cut_counts,
            non_cutters=sorted(catalog.keys()),
        )

    is_circular = record.topology == "circular"

    for name, enz in catalog.items():
        site_str = enz.recognition_seq.upper()
        site_len = len(site_str)
        if site_len == 0 or site_len > n:
            continue

        search_seq = (
            clean_seq + clean_seq[: site_len - 1]
            if is_circular and site_len > 1
            else clean_seq
        )
        found: list[RestrictionSite] = []
        seen_cuts: set[tuple[int, int]] = set()

        # Scan forward motif
        fwd_rx = re.compile(f"(?=({iupac_to_regex(site_str)}))")
        for m in fwd_rx.finditer(search_seq):
            s0 = m.start()
            if s0 >= n:
                continue
            ct_raw = s0 + enz.cut_top
            cb_raw = s0 + enz.cut_bottom
            if not is_circular and not (0 <= ct_raw <= n and 0 <= cb_raw <= n):
                continue
            s_1 = (s0 % n) + 1
            e_1 = ((s0 + site_len - 1) % n) + 1
            ct_1 = ((ct_raw - 1) % n) + 1 if is_circular else max(1, min(n, ct_raw))
            cb_1 = ((cb_raw - 1) % n) + 1 if is_circular else max(1, min(n, cb_raw))
            key = (ct_1, cb_1)
            if key in seen_cuts:
                continue
            seen_cuts.add(key)
            found.append(
                RestrictionSite(
                    enzyme=name,
                    recognition_seq=site_str,
                    site_start=s_1,
                    site_end=e_1,
                    cut_top=ct_1,
                    cut_bottom=cb_1,
                    overhang=enz.overhang,
                    is_methylation_blocked=False,
                )
            )

        # Scan reverse-complement motif for non-palindromic / Type IIS enzymes
        if not enz.is_palindromic:
            rc_str = revcomp_iupac(site_str)
            rc_rx = re.compile(f"(?=({iupac_to_regex(rc_str)}))")
            # For a hit on the reverse strand, forward-strand cuts are mirrored across site_len
            rc_cut_top = site_len - enz.cut_bottom
            rc_cut_bot = site_len - enz.cut_top
            for m in rc_rx.finditer(search_seq):
                s0 = m.start()
                if s0 >= n:
                    continue
                ct_raw = s0 + rc_cut_top
                cb_raw = s0 + rc_cut_bot
                if not is_circular and not (0 <= ct_raw <= n and 0 <= cb_raw <= n):
                    continue
                s_1 = (s0 % n) + 1
                e_1 = ((s0 + site_len - 1) % n) + 1
                ct_1 = ((ct_raw - 1) % n) + 1 if is_circular else max(1, min(n, ct_raw))
                cb_1 = ((cb_raw - 1) % n) + 1 if is_circular else max(1, min(n, cb_raw))
                key = (ct_1, cb_1)
                if key in seen_cuts:
                    continue
                seen_cuts.add(key)
                found.append(
                    RestrictionSite(
                        enzyme=name,
                        recognition_seq=site_str,
                        site_start=s_1,
                        site_end=e_1,
                        cut_top=ct_1,
                        cut_bottom=cb_1,
                        overhang=enz.overhang,
                        is_methylation_blocked=False,
                    )
                )

        found.sort(key=lambda st: (st.cut_top, st.site_start))
        sites_by_enzyme[name] = found
        cut_counts[name] = len(found)

    non_cutters = sorted(name for name, cnt in cut_counts.items() if cnt == 0)
    return EnzymeScanResult(
        enzymes=catalog,
        sites_by_enzyme=sites_by_enzyme,
        cut_counts=cut_counts,
        non_cutters=non_cutters,
    )


def enzyme_matches_category(
    enz: RestrictionEnzyme,
    cut_count: int,
    category: EnzymeCategory,
    max_cuts: int = 3,
) -> bool:
    """Return True if `enz` (with `cut_count` cuts) belongs to `category`."""
    if category == "all":
        return True
    if category == "unique":
        return cut_count == 1
    if category == "less_than_n":
        return 1 <= cut_count < max(2, int(max_cuts))
    if category == "large":
        return enz.effective_site_len > 6
    if category == "6_base":
        return enz.effective_site_len == 6
    if category == "5_base":
        return enz.effective_site_len == 5
    if category == "4_base":
        return enz.effective_site_len == 4
    if category == "type_iis":
        return enz.is_type_iis
    if category == "degenerate":
        return enz.is_degenerate
    if category == "non_cutters":
        return cut_count == 0
    return False


def filter_enzymes_by_category(
    scan: EnzymeScanResult,
    category: EnzymeCategory,
    max_cuts: int = 3,
    cutting_only_for_site_categories: bool = False,
) -> list[str]:
    """Return sorted enzyme names from `scan` matching `category`."""
    matched: list[str] = []
    for name, enz in scan.enzymes.items():
        cnt = scan.cut_counts.get(name, 0)
        if cutting_only_for_site_categories and category != "non_cutters" and cnt == 0:
            continue
        if enzyme_matches_category(enz, cnt, category, max_cuts=max_cuts):
            matched.append(name)
    matched.sort(key=lambda s: s.lower())
    return matched


def search_enzymes(
    query: str,
    enzymes: dict[str, RestrictionEnzyme],
) -> list[str]:
    """Search enzymes by name, isoschizomer name, or recognition sequence (fwd or revcomp)."""
    q = (query or "").strip()
    if not q:
        return sorted(enzymes.keys(), key=lambda s: s.lower())

    q_low = q.lower()
    q_seq = re.sub(r"[^ACGTRYSWKMBDHVN]", "", q.upper())
    q_rc = revcomp_iupac(q_seq) if len(q_seq) >= 3 else ""

    hits: list[str] = []
    for name, enz in enzymes.items():
        if q_low in name.lower():
            hits.append(name)
            continue
        if any(q_low in iso.lower() for iso in enz.isoschizomers):
            hits.append(name)
            continue
        if q_seq and (q_seq in enz.recognition_seq or (q_rc and q_rc in enz.recognition_seq)):
            hits.append(name)
            continue
    hits.sort(key=lambda s: s.lower())
    return hits


def compute_digest_fragments(
    record: SequenceRecord,
    selected_enzymes: Iterable[str],
    scan: EnzymeScanResult | None = None,
) -> list[DigestFragment]:
    """Compute DNA digest fragments for `selected_enzymes` (circular or linear topology)."""
    n = record.ungapped_length
    if n <= 0:
        return []

    scan_res = scan if scan is not None else scan_restriction_enzymes(record)
    selected_set = set(selected_enzymes)
    cuts: list[RestrictionSite] = []
    for name in selected_set:
        cuts.extend(scan_res.sites_by_enzyme.get(name, []))

    if not cuts:
        return [
            DigestFragment(
                start_bp=1,
                end_bp=n,
                length_bp=n,
                left_enzyme="Uncut",
                right_enzyme="Uncut",
                left_overhang="end",
                right_overhang="end",
            )
        ]

    # Deduplicate identical cut coordinates while keeping deterministic order
    cuts.sort(key=lambda st: (st.cut_top, st.enzyme))
    unique_cuts: list[RestrictionSite] = []
    for st in cuts:
        if not unique_cuts or unique_cuts[-1].cut_top != st.cut_top:
            unique_cuts.append(st)

    fragments: list[DigestFragment] = []
    if record.topology == "circular":
        m = len(unique_cuts)
        for i in range(m):
            c_left = unique_cuts[i]
            c_right = unique_cuts[(i + 1) % m]
            if i + 1 < m:
                frag_len = c_right.cut_top - c_left.cut_top
            else:
                frag_len = (n - c_left.cut_top) + c_right.cut_top
            if frag_len <= 0:
                frag_len = n
            start_bp = (c_left.cut_top % n) + 1
            end_bp = c_right.cut_top
            fragments.append(
                DigestFragment(
                    start_bp=start_bp,
                    end_bp=end_bp,
                    length_bp=frag_len,
                    left_enzyme=c_left.enzyme,
                    right_enzyme=c_right.enzyme,
                    left_overhang=c_left.overhang,
                    right_overhang=c_right.overhang,
                )
            )
    else:
        # Linear topology
        prev_cut = 0
        prev_enz = "5' end"
        prev_ovh: OverhangType | Literal["end"] = "end"
        for st in unique_cuts:
            frag_len = st.cut_top - prev_cut
            if frag_len > 0:
                fragments.append(
                    DigestFragment(
                        start_bp=prev_cut + 1,
                        end_bp=st.cut_top,
                        length_bp=frag_len,
                        left_enzyme=prev_enz,
                        right_enzyme=st.enzyme,
                        left_overhang=prev_ovh,
                        right_overhang=st.overhang,
                    )
                )
            prev_cut = st.cut_top
            prev_enz = st.enzyme
            prev_ovh = st.overhang
        if prev_cut < n:
            fragments.append(
                DigestFragment(
                    start_bp=prev_cut + 1,
                    end_bp=n,
                    length_bp=n - prev_cut,
                    left_enzyme=prev_enz,
                    right_enzyme="3' end",
                    left_overhang=prev_ovh,
                    right_overhang="end",
                )
            )

    fragments.sort(key=lambda f: f.length_bp, reverse=True)
    return fragments


@dataclass
class DigestResult:
    """Full in-silico restriction digest output for a single SequenceRecord."""

    record_name: str
    topology: str
    seq_length: int
    enzymes: tuple[str, ...]
    fragments: list[DigestFragment]
    fragment_sequences: list[str]
    is_uncut_circular: bool


def extract_fragment_sequence(record: SequenceRecord, frag: DigestFragment) -> str:
    """Extract the 5'->3' ungapped DNA sequence of `frag` from `record` (handling circular wrap-around)."""
    clean = record.ungapped_sequence_str.upper()
    n = len(clean)
    if n == 0 or frag.length_bp <= 0:
        return ""
    if frag.left_enzyme == "Uncut" and frag.right_enzyme == "Uncut":
        return clean
    s0 = max(0, min(n - 1, frag.start_bp - 1))
    e0 = max(0, min(n - 1, frag.end_bp - 1))
    if frag.start_bp <= frag.end_bp and frag.length_bp == (e0 - s0 + 1):
        return clean[s0 : e0 + 1]
    # Circular wrap-around fragment
    return clean[s0:] + clean[: e0 + 1]


def digest_sequence_with_fragments(
    record: SequenceRecord,
    selected_enzymes: Iterable[str],
    scan: EnzymeScanResult | None = None,
) -> DigestResult:
    """Digest `record` with `selected_enzymes`, extracting fragment coordinates and sequences."""
    enz_tuple = tuple(sorted(set(selected_enzymes), key=lambda s: s.lower()))
    frags = compute_digest_fragments(record, enz_tuple, scan=scan)
    is_uncut_circ = (
        record.topology == "circular"
        and len(frags) == 1
        and frags[0].left_enzyme == "Uncut"
        and frags[0].right_enzyme == "Uncut"
    )
    frag_seqs = [extract_fragment_sequence(record, f) for f in frags]
    return DigestResult(
        record_name=record.name,
        topology=record.topology,
        seq_length=record.ungapped_length,
        enzymes=enz_tuple,
        fragments=frags,
        fragment_sequences=frag_seqs,
        is_uncut_circular=is_uncut_circ,
    )


def build_digest_gel_lanes(
    digest_results: list[DigestResult],
    detection_method: str = "stain",
    probe_seq: str = "",
    min_probe_seed: int = 10,
) -> tuple[list["GelLane"], list[str]]:
    """Build per-lane normalized GelLanes from DigestResults.

    Uncut circular DNA sequences are excluded from the gel lanes (their names
    are returned in the second element of the tuple so the UI can notify the user).
    """
    from .gel import (
        GelBand,
        GelLane,
        compute_lane_band_intensities,
        compute_probe_overlap_span,
        format_size_label,
    )

    lanes: list[GelLane] = []
    skipped_uncut_circular: list[str] = []

    for dres in digest_results:
        if dres.is_uncut_circular:
            skipped_uncut_circular.append(dres.record_name)
            continue

        raw_weights: list[float] = []
        kept_indices: list[int] = []

        for idx, (frag, fseq) in enumerate(zip(dres.fragments, dres.fragment_sequences)):
            if detection_method == "end_label":
                w = 1.0
            elif detection_method == "southern_blot":
                span = compute_probe_overlap_span(fseq, probe_seq, min_seed=min_probe_seed)
                if span <= 0:
                    continue
                w = float(span)
            else:
                # "stain": band intensity proportional to fragment size (bp)
                w = float(max(1, frag.length_bp))
            raw_weights.append(w)
            kept_indices.append(idx)

        norm_intensities = compute_lane_band_intensities(raw_weights)
        bands: list[GelBand] = []
        for k_i, frag_idx in enumerate(kept_indices):
            frag = dres.fragments[frag_idx]
            inten = norm_intensities[k_i]
            lbl = format_size_label(frag.length_bp, "bp")
            tip = (
                f"{dres.record_name} — Fragment #{frag_idx + 1}: {frag.length_bp} bp "
                f"({frag.start_bp}..{frag.end_bp})\n"
                f"Ends: {frag.left_enzyme} ({frag.left_overhang}) / {frag.right_enzyme} ({frag.right_overhang})\n"
                f"Relative Intensity: {inten * 100.0:.1f}%"
            )
            bands.append(
                GelBand(
                    size=float(frag.length_bp),
                    intensity=inten,
                    label=lbl,
                    tooltip=tip,
                    meta={
                        "record_name": dres.record_name,
                        "frag_index": frag_idx,
                        "start_bp": frag.start_bp,
                        "end_bp": frag.end_bp,
                        "left_enzyme": frag.left_enzyme,
                        "right_enzyme": frag.right_enzyme,
                        "left_overhang": frag.left_overhang,
                        "right_overhang": frag.right_overhang,
                        "raw_weight": raw_weights[k_i],
                    },
                )
            )
        lanes.append(GelLane(name=dres.record_name, bands=bands, is_ladder=False))

    return lanes, skipped_uncut_circular


@dataclass
class DiagnosticDigestSuggestion:
    """Suggested single- or double-enzyme digest that distinguishes two sequences."""

    enzymes: tuple[str, ...]
    digest_a: DigestResult
    digest_b: DigestResult
    separation_score: float  # Symmetric migration-space distance in [0, 1]
    tier_label: str = ""

    @property
    def digest_label(self) -> str:
        return " + ".join(self.enzymes)

    @property
    def sizes_a(self) -> list[int]:
        return [f.length_bp for f in self.digest_a.fragments]

    @property
    def sizes_b(self) -> list[int]:
        return [f.length_bp for f in self.digest_b.fragments]


def _migration_pattern_distance(
    sizes_a: list[int],
    sizes_b: list[int],
    concentration_pct: float = 1.0,
) -> float:
    """Compute symmetric max-min migration distance between two fragment size lists on an agarose gel.

    Returns 0.0 if the two band patterns are indistinguishable, or a larger value
    (up to ~0.9) when at least one band in either lane is well-separated from all
    bands in the other lane.
    """
    from .gel import simulate_mobility

    if not sizes_a and not sizes_b:
        return 0.0
    if not sizes_a or not sizes_b:
        return 1.0

    ys_a = [simulate_mobility(sz, concentration_pct=concentration_pct) for sz in sizes_a]
    ys_b = [simulate_mobility(sz, concentration_pct=concentration_pct) for sz in sizes_b]

    max_diff_a = max(min(abs(ya - yb) for yb in ys_b) for ya in ys_a)
    max_diff_b = max(min(abs(yb - ya) for ya in ys_a) for yb in ys_b)
    return max(max_diff_a, max_diff_b)


def suggest_diagnostic_digests(
    record_a: SequenceRecord,
    record_b: SequenceRecord,
    concentration_pct: float = 1.0,
    max_suggestions: int = 3,
    max_bands_per_lane: int = 8,
    min_separation: float = 0.04,
    custom_enzyme_pool: Iterable[str] | None = None,
    deduplicate_isoschizomers: bool = True,
) -> tuple[list[DiagnosticDigestSuggestion], str]:
    """Suggest up to `max_suggestions` single- or double-enzyme digests distinguishing two sequences.

    When `custom_enzyme_pool` is None, uses a 3-tier adaptive commercial pool:
      - Tier 1 (default, all lengths): >= 6 non-N bp recognition sites.
      - Tier 2 (if < max_suggestions and max(|A|, |B|) < 1000 bp): adds 5-base cutters.
      - Tier 3 (if < max_suggestions and max(|A|, |B|) < 500 bp): adds 4-base cutters.

    Any digest leaving a circular sequence uncut is excluded as unsuitable.
    Returns `(suggestions, pool_description)`.
    """
    if record_a.is_toggled_protein or record_b.is_toggled_protein:
        return [], "N/A (protein sequence)"
    len_a = record_a.ungapped_length
    len_b = record_b.ungapped_length
    if len_a == 0 or len_b == 0:
        return [], "Empty sequence"

    catalog = get_enzyme_catalog(
        deduplicate_isoschizomers=deduplicate_isoschizomers,
        use_biopython=False,
    )
    scan_a = scan_restriction_enzymes(record_a, enzymes=catalog)
    scan_b = scan_restriction_enzymes(record_b, enzymes=catalog)

    max_len = max(len_a, len_b)

    def _evaluate_pool(pool_names: list[str], tier_lbl: str) -> list[tuple[float, DiagnosticDigestSuggestion]]:
        # Filter out enzymes that never cut either sequence or cut too frequently
        usable: list[str] = []
        for name in pool_names:
            ca = scan_a.cut_counts.get(name, 0)
            cb = scan_b.cut_counts.get(name, 0)
            if ca == 0 and cb == 0:
                continue
            if ca > max_bands_per_lane or cb > max_bands_per_lane:
                continue
            usable.append(name)

        scored: list[tuple[float, DiagnosticDigestSuggestion]] = []

        def _score_combo(enz_tuple: tuple[str, ...]) -> None:
            da = digest_sequence_with_fragments(record_a, enz_tuple, scan=scan_a)
            db = digest_sequence_with_fragments(record_b, enz_tuple, scan=scan_b)
            # Exclude digests that leave a circular sequence uncut
            if da.is_uncut_circular or db.is_uncut_circular:
                return
            if len(da.fragments) > max_bands_per_lane or len(db.fragments) > max_bands_per_lane:
                return
            sa = [f.length_bp for f in da.fragments]
            sb = [f.length_bp for f in db.fragments]
            if sa == sb:
                return
            sep = _migration_pattern_distance(sa, sb, concentration_pct=concentration_pct)
            if sep < min_separation:
                return

            # Composite score: separation + simplicity bonus for single digest - clutter penalty
            n_bands = max(len(sa), len(sb))
            simplicity_bonus = 0.035 if len(enz_tuple) == 1 else 0.0
            clutter_penalty = max(0, n_bands - 4) * 0.015
            tiny_penalty = 0.02 if any(sz < 100 for sz in sa + sb) else 0.0
            rank_score = sep + simplicity_bonus - clutter_penalty - tiny_penalty
            scored.append(
                (
                    rank_score,
                    DiagnosticDigestSuggestion(
                        enzymes=enz_tuple,
                        digest_a=da,
                        digest_b=db,
                        separation_score=sep,
                        tier_label=tier_lbl,
                    ),
                )
            )

        # 1. Single digests
        for name in usable:
            _score_combo((name,))

        # 2. Double digests (cap pairwise pool to top 40 enzymes by low cut count for speed)
        pair_pool = sorted(
            usable,
            key=lambda n: (
                abs(scan_a.cut_counts.get(n, 0) - scan_b.cut_counts.get(n, 0)) == 0,
                scan_a.cut_counts.get(n, 0) + scan_b.cut_counts.get(n, 0),
                n.lower(),
            ),
        )[:40]
        for i in range(len(pair_pool)):
            e1 = pair_pool[i]
            c1a = scan_a.cut_counts.get(e1, 0)
            c1b = scan_b.cut_counts.get(e1, 0)
            for j in range(i + 1, len(pair_pool)):
                e2 = pair_pool[j]
                if (c1a + scan_a.cut_counts.get(e2, 0)) > max_bands_per_lane:
                    continue
                if (c1b + scan_b.cut_counts.get(e2, 0)) > max_bands_per_lane:
                    continue
                _score_combo(tuple(sorted((e1, e2), key=lambda s: s.lower())))

        scored.sort(
            key=lambda item: (item[0], item[1].separation_score, -len(item[1].enzymes)),
            reverse=True,
        )
        return scored

    def _select_diverse(
        existing: list[DiagnosticDigestSuggestion],
        candidates: list[tuple[float, DiagnosticDigestSuggestion]],
        limit: int,
    ) -> list[DiagnosticDigestSuggestion]:
        chosen = list(existing)
        used_combos = {s.enzymes for s in chosen}
        used_enzymes = {e for s in chosen for e in s.enzymes}

        # Pass 1: prefer completely disjoint enzyme sets
        for _sc, sug in candidates:
            if len(chosen) >= limit:
                break
            if sug.enzymes in used_combos:
                continue
            if any(e in used_enzymes for e in sug.enzymes):
                continue
            chosen.append(sug)
            used_combos.add(sug.enzymes)
            used_enzymes.update(sug.enzymes)

        # Pass 2: if still < limit, allow overlapping enzymes with distinct combos
        for _sc, sug in candidates:
            if len(chosen) >= limit:
                break
            if sug.enzymes in used_combos:
                continue
            chosen.append(sug)
            used_combos.add(sug.enzymes)

        return chosen

    if custom_enzyme_pool is not None:
        pool_list = [n for n in custom_enzyme_pool if n in catalog]
        cands = _evaluate_pool(pool_list, "Custom pool")
        chosen = _select_diverse([], cands, max_suggestions)
        return chosen, f"Custom pool ({len(pool_list)} enzymes)"

    # Tier 1: Commercial >= 6 non-N bp cutters
    tier1_pool = [
        name
        for name, enz in catalog.items()
        if enz.commercial and enz.effective_site_len >= 6
    ]
    cands1 = _evaluate_pool(tier1_pool, ">=6 bp")
    chosen = _select_diverse([], cands1, max_suggestions)
    pool_desc = f"Commercial >=6 bp ({len(tier1_pool)})"

    # Tier 2: Fallback to include 5-base cutters if < max_suggestions and max_len < 1000 bp
    if len(chosen) < max_suggestions and max_len < 1000:
        tier2_pool = [
            name
            for name, enz in catalog.items()
            if enz.commercial and enz.effective_site_len >= 5
        ]
        cands2 = _evaluate_pool(tier2_pool, "+5 bp fallback")
        chosen = _select_diverse(chosen, cands2, max_suggestions)
        pool_desc = f"Commercial >=6 bp + 5 bp fallback (<1000 bp)"

    # Tier 3: Fallback to include 4-base cutters if still < max_suggestions and max_len < 500 bp
    if len(chosen) < max_suggestions and max_len < 500:
        tier3_pool = [
            name
            for name, enz in catalog.items()
            if enz.commercial and enz.effective_site_len >= 4
        ]
        cands3 = _evaluate_pool(tier3_pool, "+4 bp fallback")
        chosen = _select_diverse(chosen, cands3, max_suggestions)
        pool_desc = f"Commercial >=6 bp + 5 & 4 bp fallback (<500 bp)"

    return chosen, pool_desc
