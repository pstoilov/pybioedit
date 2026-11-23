"""Palettes, genetic code tables, feature types, and IUPAC translation maps."""

NUC_COLORS: dict[str, tuple[str, str]] = {
    # Standard ABI Sanger colors on white background
    "A": ("#ffffff", "#2e7d32"),  # Green
    "C": ("#ffffff", "#1565c0"),  # Blue
    "G": ("#ffffff", "#212121"),  # Black
    "T": ("#ffffff", "#c62828"),  # Red
    "U": ("#ffffff", "#c62828"),  # Red
    # IUPAC ambiguous bases in Purple
    "R": ("#ffffff", "#7b1fa2"),
    "Y": ("#ffffff", "#7b1fa2"),
    "S": ("#ffffff", "#7b1fa2"),
    "W": ("#ffffff", "#7b1fa2"),
    "K": ("#ffffff", "#7b1fa2"),
    "M": ("#ffffff", "#7b1fa2"),
    "B": ("#ffffff", "#7b1fa2"),
    "D": ("#ffffff", "#7b1fa2"),
    "H": ("#ffffff", "#7b1fa2"),
    "V": ("#ffffff", "#7b1fa2"),
    "N": ("#ffffff", "#7b1fa2"),
    # Gaps
    "-": ("#ffffff", "#9e9e9e"),
    ".": ("#ffffff", "#9e9e9e"),
}

AA_COLORS: dict[str, tuple[str, str]] = {
    # Hydrophobic (Blue)
    "A": ("#ffffff", "#1565c0"), "V": ("#ffffff", "#1565c0"),
    "L": ("#ffffff", "#1565c0"), "I": ("#ffffff", "#1565c0"),
    "M": ("#ffffff", "#1565c0"), "F": ("#ffffff", "#1565c0"),
    "W": ("#ffffff", "#1565c0"), "P": ("#ffffff", "#1565c0"),
    # Polar (Green)
    "S": ("#ffffff", "#2e7d32"), "T": ("#ffffff", "#2e7d32"),
    "N": ("#ffffff", "#2e7d32"), "Q": ("#ffffff", "#2e7d32"),
    # Aromatic / Histidine (Teal)
    "Y": ("#ffffff", "#00838f"), "H": ("#ffffff", "#00838f"),
    # Positively charged (Red)
    "K": ("#ffffff", "#c62828"), "R": ("#ffffff", "#c62828"),
    # Negatively charged (Purple)
    "D": ("#ffffff", "#7b1fa2"), "E": ("#ffffff", "#7b1fa2"),
    # Special (Orange / Amber / Black)
    "C": ("#ffffff", "#ef6c00"), "G": ("#ffffff", "#b28704"),
    "*": ("#ffffff", "#212121"),
    # Gaps
    "-": ("#ffffff", "#9e9e9e"), ".": ("#ffffff", "#9e9e9e"),
}

TRACE_COLORS: dict[str, str] = {
    "A": "#2e7d32",
    "C": "#1565c0",
    "G": "#212121",
    "T": "#c62828",
}

NUCLEIC_ACID_FEATURE_TYPES: list[str] = sorted(
    [
        "Promoter",
        "ORF",
        "CDS",
        "Exon",
        "Intron",
        "Poly-adenylation sequence",
        "Terminator",
        "Recombination Site",
        "Origin of Replication",
        "Tag",
        "Kozak Sequence",
        "IRES",
        "Shine-Dalgarno",
        "Primer site",
        "ITR",
        "LTR",
        "Other",
    ],
    key=lambda s: s.lower(),
)

PROTEIN_FEATURE_TYPES: list[str] = sorted(
    [
        "Leader peptide",
        "NLS",
        "NES",
        "Transmembrane",
        "Tag",
        "Other",
    ],
    key=lambda s: s.lower(),
)

ANNOTATION_COLOR_PALETTE: list[str] = [
    "#1565c0",  # Cobalt Blue
    "#2e7d32",  # Forest Green
    "#c62828",  # Crimson Red
    "#ef6c00",  # Deep Orange
    "#6a1b9a",  # Royal Purple
    "#00838f",  # Deep Teal
    "#ad1457",  # Magenta Rose
    "#283593",  # Indigo
    "#558b2f",  # Olive Green
    "#d84315",  # Burnt Sienna
    "#4527a0",  # Deep Violet
    "#00695c",  # Pine Teal
    "#f9a825",  # Amber Gold
    "#0277bd",  # Cerulean
    "#8e24aa",  # Orchid
    "#455a64",  # Slate Gray
]

CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AA_TO_DEFAULT_CODON: dict[str, str] = {
    "A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA",
    "F": "TTT", "G": "GGT", "H": "CAT", "I": "ATT",
    "K": "AAA", "L": "CTG", "M": "ATG", "N": "AAT",
    "P": "CCT", "Q": "CAA", "R": "CGT", "S": "TCT",
    "T": "ACT", "V": "GTG", "W": "TGG", "Y": "TAT",
    "*": "TAA", "-": "---", ".": "...", "X": "NNN",
}

COMPLEMENT_MAP = str.maketrans(
    "ACGTURYKMSWBDHVNacgturykmswbdhvn-.",
    "TGCAAYRMKSWVHDBNtgcaayrmksvwhdbn-.",
)

PAIR_TO_IUPAC: dict[frozenset[str], str] = {
    frozenset({"A", "G"}): "R",
    frozenset({"C", "T"}): "Y",
    frozenset({"G", "C"}): "S",
    frozenset({"A", "T"}): "W",
    frozenset({"G", "T"}): "K",
    frozenset({"A", "C"}): "M",
}

IUPAC_TO_BASES: dict[str, set[str]] = {
    "A": {"A"},
    "C": {"C"},
    "G": {"G"},
    "T": {"T"},
    "R": {"A", "G"},
    "Y": {"C", "T"},
    "S": {"G", "C"},
    "W": {"A", "T"},
    "K": {"G", "T"},
    "M": {"A", "C"},
    "B": {"C", "G", "T"},
    "D": {"A", "G", "T"},
    "H": {"A", "C", "T"},
    "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"},
}
