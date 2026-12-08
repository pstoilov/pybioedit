"""Unified file format registry with BioPython adapters and built-in multi-format parsers."""

from __future__ import annotations

import gzip
import importlib.util
from pathlib import Path
import re
import struct
import xml.etree.ElementTree as ET

from ..constants import ANNOTATION_COLOR_PALETTE
from ..models import (
    SequenceAnnotation,
    SequenceRecord,
    TopologyType,
    compute_consensus,
)
from .alignment_io import (
    format_clustal,
    format_fasta,
    format_genbank,
    parse_genbank,
    parse_sequences,
)

HAS_BIOPYTHON: bool = importlib.util.find_spec("Bio") is not None

EXT_TO_FORMAT: dict[str, str] = {
    ".fa": "fasta",
    ".fasta": "fasta",
    ".fas": "fasta",
    ".fna": "fasta",
    ".faa": "fasta",
    ".aln": "clustal",
    ".clustal": "clustal",
    ".gb": "genbank",
    ".gbk": "genbank",
    ".genbank": "genbank",
    ".embl": "embl",
    ".emb": "embl",
    ".dna": "snapgene",
    ".fq": "fastq",
    ".fastq": "fastq",
    ".sto": "stockholm",
    ".sth": "stockholm",
    ".nex": "nexus",
    ".nexus": "nexus",
    ".phy": "phylip",
    ".phylip": "phylip",
}


ANNOTATION_CAPABLE_FORMATS: frozenset[str] = frozenset({"genbank", "embl", "snapgene"})


def detect_file_format(path: str | Path) -> str:
    """Infer normalized format identifier from file extension (handling optional .gz suffix)."""
    p = Path(path)
    suffixes = [s.lower() for s in p.suffixes]
    if suffixes and suffixes[-1] == ".gz":
        suffixes = suffixes[:-1]
    if suffixes and suffixes[-1] in EXT_TO_FORMAT:
        return EXT_TO_FORMAT[suffixes[-1]]
    return "fasta"


def format_supports_annotations(fmt_or_path: str | Path) -> bool:
    """Return True if the given format identifier or file path supports storing feature annotations."""
    s = str(fmt_or_path).strip().lower()
    if s in ANNOTATION_CAPABLE_FORMATS:
        return True
    if "." in s or "/" in s or "\\" in s:
        return detect_file_format(fmt_or_path) in ANNOTATION_CAPABLE_FORMATS
    return False


def biopython_to_pybioedit(bio_rec) -> SequenceRecord:
    """Convert a Bio.SeqRecord.SeqRecord into a PyBioEdit SequenceRecord."""
    seq_str = str(bio_rec.seq)
    name = str(getattr(bio_rec, "id", "") or getattr(bio_rec, "name", "") or "Unnamed")
    desc = str(getattr(bio_rec, "description", "") or "")
    if desc == name or desc == "<unknown description>":
        desc = ""

    raw_ann = getattr(bio_rec, "annotations", {}) or {}
    topo_raw = str(raw_ann.get("topology", "linear")).lower()
    topology: TopologyType = "circular" if topo_raw == "circular" else "linear"

    mol_raw = str(raw_ann.get("molecule_type", "DNA")).upper()
    if "PROTEIN" in mol_raw or mol_raw == "AA":
        mol_type = "AA"
    elif "RNA" in mol_raw:
        mol_type = "RNA"
    else:
        mol_type = "DNA"

    letter_ann = getattr(bio_rec, "letter_annotations", {}) or {}
    quals = letter_ann.get("phred_quality")
    qualities = [int(q) for q in quals] if quals is not None else None

    annotations: list[SequenceAnnotation] = []
    for idx, feat in enumerate(getattr(bio_rec, "features", []) or []):
        feat_type = str(getattr(feat, "type", "misc_feature"))
        if feat_type.lower() == "source":
            continue
        loc = getattr(feat, "location", None)
        if loc is None:
            continue
        strand_val = getattr(loc, "strand", None)
        strand = "+" if strand_val == 1 else ("-" if strand_val == -1 else None)
        parts = getattr(loc, "parts", [loc])
        segs: list[tuple[int, int]] = []
        for part in parts:
            s_1 = int(part.start) + 1
            e_1 = int(part.end)
            if s_1 <= e_1:
                segs.append((s_1, e_1))
        if not segs:
            continue

        quals_dict = {
            str(k): [str(x) for x in (v if isinstance(v, list) else [v])]
            for k, v in (getattr(feat, "qualifiers", {}) or {}).items()
        }
        region_name = (quals_dict.get("region_name") or [None])[0]
        feat_name = (
            region_name
            or (quals_dict.get("gene") or [None])[0]
            or (quals_dict.get("product") or [None])[0]
            or (quals_dict.get("label") or [None])[0]
            or feat_type
        )
        feat_label = (
            (region_name[:12] if region_name else None)
            or (quals_dict.get("label") or [None])[0]
            or feat_name[:12]
        )
        raw_color = (
            (quals_dict.get("ApEinfo_fwdcolor") or [None])[0]
            or (quals_dict.get("color") or [None])[0]
        )
        color = (
            raw_color
            if (raw_color and re.match(r"^#[0-9A-Fa-f]{6}$", raw_color))
            else ANNOTATION_COLOR_PALETTE[idx % len(ANNOTATION_COLOR_PALETTE)]
        )
        notes = "; ".join(quals_dict.get("note", []))
        wrap = len(segs) >= 2 and segs[-1][0] == 1 and segs[0][1] == len(seq_str)
        annotations.append(
            SequenceAnnotation(
                label=feat_label,
                start=segs[0][0],
                end=segs[-1][1],
                category=feat_type,
                color=color,
                notes=notes,
                name=feat_name,
                strand=strand,
                segments=segs,
                wrap_around=wrap,
                qualifiers=quals_dict,
            )
        )

    rec_quals: dict[str, list[str]] = {}
    for k, v in raw_ann.items():
        if isinstance(v, (str, int, float)):
            rec_quals[str(k)] = [str(v)]
        elif isinstance(v, list):
            rec_quals[str(k)] = [str(item) for item in v]

    return SequenceRecord.from_str(
        name=name,
        seq_str=seq_str,
        description=desc,
        annotations=annotations,
        topology=topology,
        molecule_type=mol_type,  # type: ignore[arg-type]
        qualities=qualities,
        qualifiers=rec_quals,
    )


def pybioedit_to_biopython(rec: SequenceRecord):
    """Convert a PyBioEdit SequenceRecord into a Bio.SeqRecord.SeqRecord."""
    from Bio.Seq import Seq
    from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord as BioSeqRecord

    bio_rec = BioSeqRecord(
        Seq(rec.sequence_str),
        id=rec.name,
        name=rec.name,
        description=rec.description,
    )
    bio_rec.annotations["topology"] = rec.topology
    bio_rec.annotations["molecule_type"] = rec.molecule_type
    if rec.qualities is not None and len(rec.qualities) == len(rec.seq):
        bio_rec.letter_annotations["phred_quality"] = list(rec.qualities)

    seq_len = len(rec.seq)
    for ann in rec.annotations:
        segs = ann.resolved_segments(seq_len if seq_len > 0 else None)
        if not segs:
            continue
        strand_int = 1 if ann.strand == "+" else (-1 if ann.strand == "-" else None)
        locs = [FeatureLocation(s - 1, e, strand=strand_int) for s, e in segs]
        location = locs[0] if len(locs) == 1 else CompoundLocation(locs)
        quals = {k: list(v) for k, v in ann.qualifiers.items()}
        if ann.label:
            quals["label"] = [ann.label]
        if ann.name and ann.name != ann.label:
            quals["gene"] = [ann.name]
        if ann.color:
            quals["ApEinfo_fwdcolor"] = [ann.color]
        if ann.notes:
            quals["note"] = [ann.notes]
        feat_type = re.sub(r"[^A-Za-z0-9_]", "_", ann.category or "misc_feature")[:15]
        bio_rec.features.append(SeqFeature(location=location, type=feat_type, qualifiers=quals))

    return bio_rec


def parse_fastq(text: str) -> list[SequenceRecord]:
    """Parse standard 4-line FASTQ text into SequenceRecords with Phred+33 qualities."""
    lines = [ln.rstrip("\r\n") for ln in text.splitlines() if ln.strip()]
    records: list[SequenceRecord] = []
    i = 0
    while i + 3 < len(lines):
        header = lines[i]
        if not header.startswith("@"):
            i += 1
            continue
        parts = header[1:].split(None, 1)
        name = parts[0] if parts else f"Read_{len(records) + 1}"
        desc = parts[1] if len(parts) > 1 else ""
        seq_str = lines[i + 1].strip()
        qual_str = lines[i + 3].strip()
        quals = [max(0, ord(ch) - 33) for ch in qual_str[: len(seq_str)]]
        records.append(
            SequenceRecord.from_str(
                name=name,
                seq_str=seq_str,
                description=desc,
                qualities=quals if quals else None,
            )
        )
        i += 4
    return records


def format_fastq(records: list[SequenceRecord]) -> str:
    """Serialize SequenceRecords to FASTQ format (defaulting missing Phred scores to Q40 'I')."""
    out: list[str] = []
    for rec in records:
        header = f"@{rec.name} {rec.description}".strip()
        seq_s = rec.sequence_str
        if rec.qualities and len(rec.qualities) >= len(seq_s):
            qual_s = "".join(chr(min(93, max(0, q)) + 33) for q in rec.qualities[: len(seq_s)])
        else:
            qual_s = "I" * len(seq_s)
        out.extend([header, seq_s, "+", qual_s])
    return "\n".join(out) + ("\n" if out else "")


def parse_embl(text: str) -> list[SequenceRecord]:
    """Parse EMBL flat-file records (converting FT feature table into GenBank-compatible annotations)."""
    records: list[SequenceRecord] = []
    blocks = re.split(r"^//\s*$", text, flags=re.M)
    for blk in blocks:
        if not blk.strip():
            continue
        name = "EMBL_Seq"
        topology: TopologyType = "linear"
        mol_type = "DNA"
        desc_parts: list[str] = []
        ft_lines: list[str] = []
        seq_lines: list[str] = []
        in_seq = False

        for line in blk.splitlines():
            if in_seq:
                if line.startswith(" "):
                    seq_lines.append(re.sub(r"[^A-Za-z\*\-\.]", "", line))
                continue
            code = line[:2]
            body = line[5:].strip() if len(line) > 5 else ""
            if code == "ID":
                tokens = [t.strip().rstrip(";") for t in body.split(";")]
                if tokens and tokens[0]:
                    name = tokens[0].split()[0]
                upper_body = body.upper()
                if "CIRCULAR" in upper_body:
                    topology = "circular"
                if "PRT" in upper_body or "PROTEIN" in upper_body or "AA" in upper_body:
                    mol_type = "AA"
                elif "RNA" in upper_body:
                    mol_type = "RNA"
            elif code == "DE":
                if body:
                    desc_parts.append(body)
            elif code == "FT":
                ft_lines.append("     " + line[5:])
            elif code == "SQ":
                in_seq = True

        seq_str = "".join(seq_lines)
        if not seq_str:
            continue

        synthetic_gb = (
            f"LOCUS       {name} {len(seq_str)} bp DNA {topology} SYN\n"
            f"DEFINITION  {' '.join(desc_parts)}\n"
            f"FEATURES             Location/Qualifiers\n"
            + "\n".join(ft_lines)
            + f"\nORIGIN\n1 {seq_str}\n//\n"
        )
        gb_recs = parse_genbank(synthetic_gb)
        if gb_recs:
            rec = gb_recs[0]
            rec.topology = topology
            rec.molecule_type = mol_type  # type: ignore[assignment]
            if mol_type == "AA":
                rec.is_toggled_protein = True
            records.append(rec)
    return records


def format_embl(records: list[SequenceRecord]) -> str:
    """Format SequenceRecords into EMBL flat-file syntax."""
    blocks: list[str] = []
    for rec in records:
        seq_s = rec.sequence_str
        seq_len = len(seq_s)
        unit = "AA" if rec.is_toggled_protein else "BP"
        mol = "protein" if rec.is_toggled_protein else rec.molecule_type
        lines = [
            f"ID   {rec.name}; SV 1; {rec.topology}; {mol}; STD; SYN; {seq_len} {unit}.",
            "XX",
            f"AC   {rec.name};",
            "XX",
            f"DE   {rec.description or rec.name}",
            "XX",
            "FH   Key             Location/Qualifiers",
            "FH",
        ]
        for ann in rec.annotations:
            segs = ann.resolved_segments(seq_len if seq_len > 0 else None)
            if not segs:
                continue
            loc = (
                f"{segs[0][0]}..{segs[0][1]}"
                if len(segs) == 1
                else "join(" + ",".join(f"{s}..{e}" for s, e in segs) + ")"
            )
            if ann.strand == "-":
                loc = f"complement({loc})"
            key = re.sub(r"[^A-Za-z0-9_]", "_", ann.category or "misc_feature")[:15]
            lines.append(f"FT   {key:<15} {loc}")
            if ann.label:
                lines.append(f'FT                   /label="{ann.label}"')
            if ann.notes:
                lines.append(f'FT                   /note="{ann.notes}"')
        lines.append("XX")
        lines.append(f"SQ   Sequence {seq_len} {unit};")
        low = seq_s.lower()
        for i in range(0, seq_len, 60):
            chunk = low[i : i + 60]
            grouped = " ".join(chunk[j : j + 10] for j in range(0, len(chunk), 10))
            lines.append(f"     {grouped:<66}{min(seq_len, i + 60):>9}")
        lines.append("//")
        blocks.append("\n".join(lines))
    return "\n".join(blocks) + ("\n" if blocks else "")


def parse_stockholm(text: str) -> list[SequenceRecord]:
    """Parse Stockholm 1.0 multiple-sequence alignment format."""
    seq_map: dict[str, list[str]] = {}
    order: list[str] = []
    desc_map: dict[str, str] = {}

    for raw in text.splitlines():
        line = raw.strip()
        if not line or line == "//" or line.startswith("# STOCKHOLM"):
            continue
        if line.startswith("#=GS"):
            parts = line.split(None, 3)
            if len(parts) >= 4 and parts[2] == "DE":
                desc_map[parts[1]] = parts[3]
            continue
        if line.startswith("#"):
            continue
        parts = line.split(None, 1)
        if len(parts) == 2:
            sname, chunk = parts[0], re.sub(r"\s+", "", parts[1])
            if sname not in seq_map:
                seq_map[sname] = []
                order.append(sname)
            seq_map[sname].append(chunk)

    return [
        SequenceRecord.from_str(k, "".join(seq_map[k]), description=desc_map.get(k, ""))
        for k in order
    ]


def format_stockholm(records: list[SequenceRecord]) -> str:
    """Format SequenceRecords into Stockholm 1.0 alignment format."""
    if not records:
        return "# STOCKHOLM 1.0\n//\n"
    max_len = max(len(r) for r in records)
    name_w = max(len(r.name) for r in records) + 4
    lines = ["# STOCKHOLM 1.0", "#=GF ID PyBioEdit_Alignment"]
    for r in records:
        if r.description:
            lines.append(f"#=GS {r.name} DE {r.description}")
    for r in records:
        padded = r.sequence_str.ljust(max_len, "-")
        lines.append(f"{r.name.ljust(name_w)}{padded}")
    cons, _ = compute_consensus(records)
    if cons:
        lines.append(f"{'#=GC cons'.ljust(name_w)}{cons}")
    lines.append("//")
    return "\n".join(lines) + "\n"


def parse_nexus(text: str) -> list[SequenceRecord]:
    """Parse sequential or interleaved NEXUS DATA/CHARACTERS matrix blocks."""
    m = re.search(r"\bMATRIX\b(.*?);", text, flags=re.I | re.S)
    if not m:
        return []
    matrix_body = re.sub(r"\[[^\]]*\]", "", m.group(1))
    seq_map: dict[str, list[str]] = {}
    order: list[str] = []
    for raw in matrix_body.splitlines():
        line = raw.strip()
        if not line:
            continue
        parts = line.split(None, 1)
        if len(parts) == 2:
            sname = parts[0].strip("'\"")
            chunk = re.sub(r"\s+", "", parts[1])
            if sname not in seq_map:
                seq_map[sname] = []
                order.append(sname)
            seq_map[sname].append(chunk)
    return [SequenceRecord.from_str(k, "".join(seq_map[k])) for k in order]


def format_nexus(records: list[SequenceRecord], seq_type: str = "DNA") -> str:
    """Format SequenceRecords into standard NEXUS DATA block."""
    ntax = len(records)
    nchar = max((len(r) for r in records), default=0)
    dtype = "PROTEIN" if seq_type.strip().upper() == "AA" else "DNA"
    name_w = max((len(r.name) for r in records), default=8) + 4
    lines = [
        "#NEXUS",
        "BEGIN DATA;",
        f"  DIMENSIONS NTAX={ntax} NCHAR={nchar};",
        f"  FORMAT DATATYPE={dtype} MISSING=? GAP=-;",
        "  MATRIX",
    ]
    for r in records:
        safe_name = f"'{r.name}'" if re.search(r"\s", r.name) else r.name
        padded = r.sequence_str.ljust(nchar, "-")
        lines.append(f"    {safe_name.ljust(name_w)}{padded}")
    lines.extend(["  ;", "END;"])
    return "\n".join(lines) + "\n"


def parse_snapgene_bytes(raw: bytes, fallback_name: str = "SnapGene_Construct") -> list[SequenceRecord]:
    """Parse binary SnapGene (.dna) TLV packets (sequence, topology, XML features, notes)."""
    if len(raw) < 14 or raw[0] != 0x09:
        raise ValueError("Invalid SnapGene (.dna) binary header.")

    pos = 0
    seq_str = ""
    topology: TopologyType = "linear"
    strandedness = "double"
    methylation: set[str] = set()
    description = ""
    notes = ""
    annotations: list[SequenceAnnotation] = []

    while pos + 5 <= len(raw):
        pkt_type = raw[pos]
        pkt_len = struct.unpack(">I", raw[pos + 1 : pos + 5])[0]
        pos += 5
        if pos + pkt_len > len(raw):
            break
        payload = raw[pos : pos + pkt_len]
        pos += pkt_len

        if pkt_type == 0x00 and len(payload) >= 1:
            flags = payload[0]
            topology = "circular" if (flags & 0x01) else "linear"
            strandedness = "double" if (flags & 0x02) else "single"
            if flags & 0x04:
                methylation.add("Dam")
            if flags & 0x08:
                methylation.add("Dcm")
            seq_str = payload[1:].decode("ascii", errors="ignore").strip()
        elif pkt_type == 0x0A:
            xml_text = payload.decode("utf-8", errors="replace").strip()
            try:
                root = ET.fromstring(xml_text)
                for idx, feat_el in enumerate(root.findall(".//Feature")):
                    f_name = feat_el.attrib.get("name", f"Feature_{idx + 1}")
                    f_type = feat_el.attrib.get("type", "misc_feature")
                    dir_raw = feat_el.attrib.get("directionality", "0")
                    strand = "+" if dir_raw == "1" else ("-" if dir_raw == "2" else None)
                    segs: list[tuple[int, int]] = []
                    color = ANNOTATION_COLOR_PALETTE[idx % len(ANNOTATION_COLOR_PALETTE)]
                    for seg_el in feat_el.findall("./Segment"):
                        rng = seg_el.attrib.get("range", "")
                        if "-" in rng:
                            a_s, b_s = rng.split("-", 1)
                            if a_s.isdigit() and b_s.isdigit():
                                segs.append((int(a_s), int(b_s)))
                        seg_col = seg_el.attrib.get("color", "")
                        if re.match(r"^#[0-9A-Fa-f]{6}$", seg_col):
                            color = seg_col.lower()
                    f_notes: list[str] = []
                    quals: dict[str, list[str]] = {}
                    for q_el in feat_el.findall("./Q"):
                        q_name = q_el.attrib.get("name", "")
                        val_el = q_el.find("./V")
                        q_val = (val_el.attrib.get("text") or val_el.attrib.get("int") or "") if val_el is not None else ""
                        if q_name:
                            quals.setdefault(q_name, []).append(q_val)
                            if q_name == "note" and q_val:
                                f_notes.append(q_val)
                    if segs:
                        wrap = any(s > e for s, e in segs)
                        annotations.append(
                            SequenceAnnotation(
                                label=f_name[:12],
                                start=segs[0][0],
                                end=segs[-1][1],
                                category=f_type,
                                color=color,
                                notes="; ".join(f_notes),
                                name=f_name,
                                strand=strand,
                                segments=segs,
                                wrap_around=wrap,
                                qualifiers=quals,
                            )
                        )
            except ET.ParseError:
                pass
        elif pkt_type == 0x06:
            xml_text = payload.decode("utf-8", errors="replace").strip()
            try:
                root = ET.fromstring(xml_text)
                desc_el = root.find(".//Description")
                if desc_el is not None and desc_el.text:
                    description = desc_el.text.strip()
                com_el = root.find(".//Comments")
                if com_el is not None and com_el.text:
                    notes = com_el.text.strip()
            except ET.ParseError:
                pass

    if not seq_str:
        raise ValueError("No DNA sequence packet found inside SnapGene (.dna) file.")

    return [
        SequenceRecord.from_str(
            name=fallback_name,
            seq_str=seq_str,
            description=description,
            notes=notes,
            annotations=annotations,
            topology=topology,
            molecule_type="DNA",
            strandedness=strandedness,  # type: ignore[arg-type]
            methylation=methylation,
        )
    ]


def format_snapgene_bytes(rec: SequenceRecord) -> bytes:
    """Serialize a SequenceRecord (with circular flags and XML features) into SnapGene .dna binary."""
    seq_bytes = rec.ungapped_sequence_str.upper().encode("ascii", errors="ignore")
    flags = 0x02
    if rec.topology == "circular":
        flags |= 0x01
    if "Dam" in rec.methylation:
        flags |= 0x04
    if "Dcm" in rec.methylation:
        flags |= 0x08

    cookie_payload = b"SnapGene" + struct.pack(">HHH", 1, 15, 2)
    out = bytearray()
    out.append(0x09)
    out.extend(struct.pack(">I", len(cookie_payload)))
    out.extend(cookie_payload)

    dna_payload = bytes([flags]) + seq_bytes
    out.append(0x00)
    out.extend(struct.pack(">I", len(dna_payload)))
    out.extend(dna_payload)

    if rec.annotations:
        root = ET.Element("Features", nextValidID=str(len(rec.annotations) + 1))
        for idx, ann in enumerate(rec.annotations, start=1):
            dir_code = "1" if ann.strand == "+" else ("2" if ann.strand == "-" else "0")
            f_el = ET.SubElement(
                root,
                "Feature",
                name=ann.name or ann.label or f"Feature_{idx}",
                type=ann.category or "misc_feature",
                directionality=dir_code,
            )
            segs = ann.segments if ann.segments else (
                [(ann.start, ann.end)] if (ann.start and ann.end) else []
            )
            for s, e in segs:
                ET.SubElement(
                    f_el,
                    "Segment",
                    range=f"{s}-{e}",
                    color=ann.color or "#1565c0",
                    type="standard",
                )
            if ann.notes:
                q_el = ET.SubElement(f_el, "Q", name="note")
                ET.SubElement(q_el, "V", text=ann.notes)
        xml_bytes = ET.tostring(root, encoding="utf-8")
        out.append(0x0A)
        out.extend(struct.pack(">I", len(xml_bytes)))
        out.extend(xml_bytes)

    return bytes(out)


def read_sequence_file(path: str | Path, fmt: str | None = None) -> list[SequenceRecord]:
    """Read sequences and annotations from any supported format (auto-detecting BioPython if present)."""
    p = Path(path)
    resolved_fmt = (fmt or detect_file_format(p)).strip().lower()
    is_gz = p.suffix.lower() == ".gz"

    if resolved_fmt == "snapgene":
        raw_bytes = gzip.open(p, "rb").read() if is_gz else p.read_bytes()
        if HAS_BIOPYTHON:
            try:
                import io
                from Bio import SeqIO

                bio_recs = list(SeqIO.parse(io.BytesIO(raw_bytes), "snapgene"))
                if bio_recs:
                    recs = [biopython_to_pybioedit(br) for br in bio_recs]
                    for r in recs:
                        if r.name in ("Unnamed", "<unknown name>", "."):
                            r.name = p.stem
                    return recs
            except Exception:
                pass
        return parse_snapgene_bytes(raw_bytes, fallback_name=p.stem)

    if is_gz:
        text = gzip.open(p, "rt", encoding="utf-8", errors="replace").read()
    else:
        text = p.read_text(encoding="utf-8", errors="replace")

    if resolved_fmt == "fastq":
        return parse_fastq(text)
    if resolved_fmt == "embl":
        return parse_embl(text)
    if resolved_fmt == "stockholm":
        return parse_stockholm(text)
    if resolved_fmt == "nexus":
        return parse_nexus(text)
    if resolved_fmt == "genbank":
        return parse_genbank(text)

    if HAS_BIOPYTHON and resolved_fmt in ("phylip", "clustal"):
        try:
            import io
            from Bio import SeqIO

            bio_recs = list(SeqIO.parse(io.StringIO(text), resolved_fmt))
            if bio_recs:
                return [biopython_to_pybioedit(br) for br in bio_recs]
        except Exception:
            pass

    return parse_sequences(text)


def write_sequence_file(
    path: str | Path,
    records: list[SequenceRecord],
    fmt: str | None = None,
    seq_type: str = "DNA",
) -> None:
    """Write SequenceRecords to disk in the requested or extension-inferred format."""
    p = Path(path)
    resolved_fmt = (fmt or detect_file_format(p)).strip().lower()

    if resolved_fmt == "snapgene":
        if not records:
            raise ValueError("Cannot write an empty SnapGene (.dna) file.")
        p.write_bytes(format_snapgene_bytes(records[0]))
        return

    if resolved_fmt == "genbank":
        content = format_genbank(records, seq_type=seq_type)
    elif resolved_fmt == "embl":
        content = format_embl(records)
    elif resolved_fmt == "fastq":
        content = format_fastq(records)
    elif resolved_fmt == "clustal":
        content = format_clustal(records)
    elif resolved_fmt == "stockholm":
        content = format_stockholm(records)
    elif resolved_fmt == "nexus":
        content = format_nexus(records, seq_type=seq_type)
    else:
        content = format_fasta(records)

    p.write_text(content, encoding="utf-8")
