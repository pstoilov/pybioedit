"""Parsers and formatters for FASTA, Clustal, GenBank, PHYLIP, and SVG figures."""

from __future__ import annotations

from datetime import date
import re

from ..constants import AA_COLORS, ANNOTATION_COLOR_PALETTE, NUC_COLORS
from ..models import SequenceAnnotation, SequenceRecord, compute_consensus

_GB_KEY_TO_CATEGORY: dict[str, str] = {
    "promoter": "Promoter",
    "orf": "ORF",
    "cds": "CDS",
    "mrna": "mRNA",
    "transcript": "transcript",
    "exon": "Exon",
    "intron": "Intron",
    "polya_signal": "Poly-adenylation sequence",
    "polya_site": "Poly-adenylation sequence",
    "terminator": "Terminator",
    "misc_recomb": "Recombination Site",
    "rep_origin": "Origin of Replication",
    "primer_bind": "Primer site",
    "ltr": "LTR",
    "itr": "ITR",
    "sig_peptide": "Leader peptide",
    "transmembrane": "Transmembrane",
}

_CATEGORY_TO_GB_KEY: dict[str, str] = {
    "promoter": "promoter",
    "orf": "CDS",
    "cds": "CDS",
    "mrna": "mRNA",
    "transcript": "transcript",
    "exon": "exon",
    "intron": "intron",
    "poly-adenylation sequence": "polyA_signal",
    "terminator": "terminator",
    "recombination site": "misc_recomb",
    "origin of replication": "rep_origin",
    "tag": "misc_feature",
    "kozak sequence": "regulatory",
    "ires": "regulatory",
    "shine-dalgarno": "regulatory",
    "primer site": "primer_bind",
    "itr": "repeat_region",
    "ltr": "LTR",
    "leader peptide": "sig_peptide",
    "nls": "misc_feature",
    "nes": "misc_feature",
    "transmembrane": "transmembrane",
    "other": "misc_feature",
}


def _parse_genbank_location(loc_str: str) -> tuple[str | None, list[tuple[int, int]]]:
    """Parse a GenBank location descriptor into (strand, [(start, end), ...])."""
    cleaned = re.sub(r"\s+", "", loc_str)
    strand: str | None = "-" if "complement(" in cleaned.lower() else "+"

    stripped = re.sub(r"(?:complement|join|order|bond)\(|[()<>]", "", cleaned, flags=re.IGNORECASE)
    segments: list[tuple[int, int]] = []
    for token in stripped.split(","):
        token = token.strip()
        if not token:
            continue
        if ":" in token:
            token = token.split(":", 1)[1]
        m_range = re.match(r"^(\d+)\.{2}(\d+)$", token)
        if m_range:
            s, e = int(m_range.group(1)), int(m_range.group(2))
            segments.append((min(s, e), max(s, e)))
            continue
        m_site = re.match(r"^(\d+)\^(\d+)$", token)
        if m_site:
            s, e = int(m_site.group(1)), int(m_site.group(2))
            segments.append((min(s, e), max(s, e)))
            continue
        m_single = re.match(r"^(\d+)$", token)
        if m_single:
            pos = int(m_single.group(1))
            segments.append((pos, pos))
            continue

    return strand, segments


def resolve_genbank_feature_metadata(
    feat_key: str,
    qualifiers: dict[str, list[str]],
    color_idx: int = 0,
) -> tuple[str, str, str, str, bool]:
    """Resolve (name, label, category, color, used_palette) from GenBank feature qualifiers.

    Shared by the built-in GenBank parser and Biopython conversion layer so
    qualifier priority (region_name > gene > product > label > standard_name > locus_tag)
    and color extraction stay consistent.
    """
    region_name = (qualifiers.get("region_name") or [None])[0]
    name = (
        region_name
        or (qualifiers.get("gene") or [None])[0]
        or (qualifiers.get("product") or [None])[0]
        or (qualifiers.get("label") or [None])[0]
        or (qualifiers.get("standard_name") or [None])[0]
        or (qualifiers.get("locus_tag") or [None])[0]
        or feat_key
    )
    label = (
        (region_name[:12] if region_name else None)
        or (qualifiers.get("label") or [None])[0]
        or name[:12]
    )

    std_names = qualifiers.get("standard_name", [])
    mapped_cat = _GB_KEY_TO_CATEGORY.get(feat_key.lower())
    if std_names and std_names[0] and (mapped_cat is None or mapped_cat == "Other"):
        category = std_names[0]
    elif mapped_cat is not None:
        category = mapped_cat
    else:
        category = feat_key

    raw_color = (
        (qualifiers.get("color") or [None])[0]
        or (qualifiers.get("ApEinfo_fwdcolor") or [None])[0]
        or (qualifiers.get("ApEinfo_revcolor") or [None])[0]
        or (qualifiers.get("ugene_color") or [None])[0]
    )
    if raw_color and re.match(r"^#[0-9A-Fa-f]{6}$", raw_color.strip()):
        color = raw_color.strip().lower()
        used_palette = False
    else:
        color = ANNOTATION_COLOR_PALETTE[color_idx % len(ANNOTATION_COLOR_PALETTE)]
        used_palette = True

    return name, label, category, color, used_palette


def _parse_genbank_features(
    features_lines: list[str], seq_len: int
) -> list[SequenceAnnotation]:
    """Parse a GenBank FEATURES table into a list of SequenceAnnotation objects."""
    raw_entries: list[tuple[str, str, list[str]]] = []
    cur_key: str | None = None
    cur_loc_parts: list[str] = []
    cur_qual_lines: list[str] = []
    in_qualifiers = False

    for raw_line in features_lines:
        if not raw_line.strip():
            continue
        m_feat = re.match(r"^\s{5}(\S+)\s+(.+)$", raw_line)
        if m_feat and not raw_line.startswith(" " * 6):
            if cur_key is not None:
                raw_entries.append((cur_key, "".join(cur_loc_parts), cur_qual_lines))
            cur_key = m_feat.group(1).strip()
            cur_loc_parts = [m_feat.group(2).strip()]
            cur_qual_lines = []
            in_qualifiers = False
        elif cur_key is not None:
            content = raw_line.strip()
            if not in_qualifiers and not content.startswith("/"):
                cur_loc_parts.append(content)
            else:
                in_qualifiers = True
                cur_qual_lines.append(content)

    if cur_key is not None:
        raw_entries.append((cur_key, "".join(cur_loc_parts), cur_qual_lines))

    annotations: list[SequenceAnnotation] = []
    color_idx = 0

    for feat_key, loc_str, qual_lines in raw_entries:
        qualifiers: dict[str, list[str]] = {}
        i = 0
        while i < len(qual_lines):
            qline = qual_lines[i]
            if not qline.startswith("/"):
                i += 1
                continue
            eq_pos = qline.find("=")
            if eq_pos == -1:
                qname = qline[1:].strip()
                qualifiers.setdefault(qname, []).append("")
                i += 1
                continue

            qname = qline[1:eq_pos].strip()
            val_part = qline[eq_pos + 1 :].strip()
            if val_part.startswith('"'):
                buf = [val_part[1:]]
                while True:
                    cur_seg = buf[-1]
                    temp = cur_seg.replace('""', "")
                    if temp.endswith('"'):
                        buf[-1] = cur_seg[:-1]
                        break
                    i += 1
                    if i >= len(qual_lines):
                        break
                    buf.append(qual_lines[i])
                sep = "" if qname == "translation" else " "
                val_clean = sep.join(part.strip() for part in buf).replace('""', '"')
                qualifiers.setdefault(qname, []).append(val_clean)
            else:
                qualifiers.setdefault(qname, []).append(val_part)
            i += 1

        strand, segments = _parse_genbank_location(loc_str)
        if not segments:
            continue

        if feat_key.lower() == "source":
            has_user_meta = any(
                k in qualifiers
                for k in ("label", "gene", "product", "standard_name", "color", "ApEinfo_fwdcolor")
            )
            if not has_user_meta and segments == [(1, seq_len)]:
                continue

        name, label, category, color, used_palette = resolve_genbank_feature_metadata(
            feat_key, qualifiers, color_idx=color_idx
        )
        if used_palette:
            color_idx += 1

        raw_notes = list(qualifiers.get("note", []))
        cleaned_notes: list[str] = []
        for n_item in raw_notes:
            if n_item.strip().lower() == "strand:none":
                strand = None
            else:
                cleaned_notes.append(n_item)

        for extra_q in ("product", "function", "codon_start", "transl_table", "bound_moiety"):
            for qv in qualifiers.get(extra_q, []):
                if qv and qv != name and qv not in cleaned_notes:
                    cleaned_notes.append(f"{extra_q}: {qv}")

        notes = "; ".join(cleaned_notes)

        annotations.append(
            SequenceAnnotation(
                label=label,
                start=segments[0][0],
                end=segments[-1][1],
                category=category,
                color=color,
                notes=notes,
                name=name,
                strand=strand,
                segments=segments,
                qualifiers=qualifiers,
            )
        )

    return annotations


def parse_genbank(text: str) -> list[SequenceRecord]:
    """Parse one or more GenBank records, applying FEATURES annotations to each SequenceRecord."""
    records: list[SequenceRecord] = []
    blocks = re.split(r"^//\s*$", text, flags=re.M)

    for blk in blocks:
        if not blk.strip() or "ORIGIN" not in blk:
            continue

        lines = blk.splitlines()
        name = "GenBank_Seq"
        is_protein_locus = False
        definition_parts: list[str] = []
        in_definition = False
        in_features = False
        feature_lines: list[str] = []
        origin_lines: list[str] = []
        in_origin = False

        for line in lines:
            if in_origin:
                origin_lines.append(line)
                continue

            if line.startswith("LOCUS"):
                parts = line.split()
                if len(parts) >= 2:
                    name = parts[1]
                upper_tokens = {p.upper() for p in parts[2:]}
                is_circular_locus = "CIRCULAR" in upper_tokens
                if "AA" in upper_tokens or "PRT" in upper_tokens or "PROTEIN" in upper_tokens:
                    is_protein_locus = True
                in_definition = False
                in_features = False
                continue

            if line.startswith("DEFINITION"):
                in_definition = True
                in_features = False
                def_text = line[len("DEFINITION") :].strip()
                if def_text:
                    definition_parts.append(def_text)
                continue

            if line.startswith("FEATURES"):
                in_definition = False
                in_features = True
                continue

            if line.startswith("ORIGIN"):
                in_definition = False
                in_features = False
                in_origin = True
                continue

            if line and not line[0].isspace():
                in_definition = False
                if line.startswith(("BASE COUNT", "CONTIG", "WGS")):
                    in_features = False
                continue

            if in_definition:
                definition_parts.append(line.strip())
            elif in_features:
                feature_lines.append(line)

        origin_part = "\n".join(origin_lines)
        seq_chars = re.sub(r"[^A-Za-z\*\-\.]", "", origin_part)
        if not seq_chars:
            continue

        description = " ".join(definition_parts).strip()
        if description.endswith("."):
            description = description[:-1].strip()

        annotations = _parse_genbank_features(feature_lines, len(seq_chars))
        rec = SequenceRecord.from_str(
            name=name,
            seq_str=seq_chars,
            description=description,
            annotations=annotations,
            topology="circular" if is_circular_locus else "linear",
        )
        if is_protein_locus:
            rec.is_toggled_protein = True
        records.append(rec)

    return records


def _wrap_genbank_field(prefix: str, text: str, width: int = 80, indent: int = 21) -> list[str]:
    """Wrap a GenBank feature or qualifier line to 80 columns with proper continuation indent."""
    full = f"{prefix}{text}"
    if len(full) <= width:
        return [full]
    out: list[str] = []
    pad = " " * indent
    first_avail = max(10, width - len(prefix))
    out.append(f"{prefix}{text[:first_avail]}")
    pos = first_avail
    cont_avail = max(10, width - indent)
    while pos < len(text):
        out.append(f"{pad}{text[pos : pos + cont_avail]}")
        pos += cont_avail
    return out


def format_genbank(records: list[SequenceRecord], seq_type: str = "DNA") -> str:
    """Format SequenceRecord(s) including all SequenceAnnotations into GenBank flat-file format."""
    today_str = date.today().strftime("%d-%b-%Y").upper()
    blocks: list[str] = []

    for rec in records:
        locus_name = re.sub(r"\s+", "_", rec.name.strip()) or "Unnamed"
        seq_str = rec.sequence_str
        seq_len = len(seq_str)
        is_aa = rec.is_toggled_protein or seq_type.strip().upper() == "AA"
        unit = "aa" if is_aa else "bp"
        mol_type = "AA" if is_aa else "DNA"
        division = "PRT" if is_aa else "SYN"

        lines: list[str] = []
        topo_str = f"{rec.topology:<8}"
        lines.append(
            f"LOCUS       {locus_name:<16} {seq_len:>7} {unit}    {mol_type:<7} {topo_str} {division} {today_str}"
        )
        definition = rec.description.strip() if rec.description.strip() else rec.name
        lines.extend(_wrap_genbank_field("DEFINITION  ", definition, width=80, indent=12))
        lines.append(f"ACCESSION   {locus_name}")
        lines.append(f"VERSION     {locus_name}.1")
        lines.append("KEYWORDS    .")
        lines.append("SOURCE      synthetic construct")
        lines.append("  ORGANISM  synthetic construct")
        lines.append("            other sequences; artificial sequences.")
        lines.append("FEATURES             Location/Qualifiers")

        if seq_len > 0:
            lines.append(f"     {'source':<16}1..{seq_len}")
            lines.append(f'{" " * 21}/organism="synthetic construct"')
            if not is_aa:
                lines.append(f'{" " * 21}/mol_type="other DNA"')

        for ann in rec.annotations:
            cat_key = ann.category.strip().lower()
            gb_key = _CATEGORY_TO_GB_KEY.get(cat_key)
            if not gb_key:
                sanitized = re.sub(r"[^A-Za-z0-9_]", "_", ann.category.strip())
                gb_key = sanitized[:15] if sanitized else "misc_feature"

            segs = ann.resolved_segments(seq_len if seq_len > 0 else None)
            if not segs:
                continue
            if len(segs) == 1:
                s, e = segs[0]
                loc_expr = f"{s}..{e}" if s != e else f"{s}"
            else:
                loc_expr = "join(" + ",".join(
                    f"{s}..{e}" if s != e else f"{s}" for s, e in segs
                ) + ")"
            if ann.strand == "-":
                loc_expr = f"complement({loc_expr})"

            feat_prefix = f"     {gb_key:<16}"
            lines.extend(_wrap_genbank_field(feat_prefix, loc_expr, width=80, indent=21))

            qual_pad = " " * 21
            if ann.label:
                esc_label = ann.label.replace('"', '""')
                lines.extend(_wrap_genbank_field(qual_pad, f'/label="{esc_label}"'))
            if ann.name and ann.name != ann.label:
                esc_name = ann.name.replace('"', '""')
                lines.extend(_wrap_genbank_field(qual_pad, f'/gene="{esc_name}"'))
            if ann.category:
                esc_cat = ann.category.replace('"', '""')
                lines.extend(_wrap_genbank_field(qual_pad, f'/standard_name="{esc_cat}"'))
            if ann.color:
                lines.append(f'{qual_pad}/ApEinfo_fwdcolor="{ann.color}"')
                lines.append(f'{qual_pad}/ApEinfo_revcolor="{ann.color}"')
            if ann.strand is None:
                lines.append(f'{qual_pad}/note="strand:none"')
            if ann.notes:
                esc_notes = ann.notes.replace('"', '""')
                lines.extend(_wrap_genbank_field(qual_pad, f'/note="{esc_notes}"'))

        lines.append("ORIGIN")
        lower_seq = seq_str.lower()
        for i in range(0, seq_len, 60):
            row_chunk = lower_seq[i : i + 60]
            ten_blocks = " ".join(row_chunk[j : j + 10] for j in range(0, len(row_chunk), 10))
            lines.append(f"{i + 1:>9} {ten_blocks}")
        lines.append("//")
        blocks.append("\n".join(lines))

    return "\n".join(blocks) + ("\n" if blocks else "")


def parse_sequences(text: str) -> list[SequenceRecord]:
    text = text.strip()
    if not text:
        return []
    lines = text.splitlines()
    first = lines[0].strip()

    if first.startswith(">"):
        records, name, desc, buf = [], "", "", []
        for line in lines:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records.append(SequenceRecord.from_str(name, "".join(buf), desc))
                parts = line[1:].split(None, 1)
                name = parts[0] if parts else "Seq"
                desc = parts[1] if len(parts) > 1 else ""
                buf = []
            else:
                buf.append(re.sub(r"\s+", "", line))
        if name:
            records.append(SequenceRecord.from_str(name, "".join(buf), desc))
        return records

    if first.upper().startswith("CLUSTAL"):
        seq_map: dict[str, list[str]] = {}
        order: list[str] = []
        for line in lines[1:]:
            if not line.strip() or line[0].isspace():
                continue
            parts = line.split()
            if len(parts) >= 2:
                sname, chunk = parts[0], parts[1]
                if sname not in seq_map:
                    seq_map[sname] = []
                    order.append(sname)
                seq_map[sname].append(chunk)
        return [SequenceRecord.from_str(k, "".join(seq_map[k])) for k in order]

    if first.startswith("LOCUS"):
        return parse_genbank(text)

    if re.match(r"^\d+\s+\d+$", first):
        records = []
        for line in lines[1:]:
            parts = line.strip().split(None, 1)
            if len(parts) == 2:
                records.append(
                    SequenceRecord.from_str(parts[0], re.sub(r"\s+", "", parts[1]))
                )
        return records

    cleaned = re.sub(r"\s+", "", text)
    return [SequenceRecord.from_str("Clipboard_Seq", cleaned)]


def format_fasta(records: list[SequenceRecord]) -> str:
    out = []
    for r in records:
        header = f">{r.name} {r.description}".strip()
        seq = r.sequence_str
        wrapped = "\n".join(seq[i : i + 80] for i in range(0, len(seq), 80))
        out.append(f"{header}\n{wrapped}")
    return "\n".join(out) + "\n"


def format_clustal(records: list[SequenceRecord]) -> str:
    if not records:
        return ""
    max_len = max(len(r) for r in records)
    name_w = max(len(r.name) for r in records) + 4
    out = ["CLUSTAL W (PyBioEdit) multiple sequence alignment\n"]
    for start in range(0, max_len, 60):
        for r in records:
            chunk = r.sequence_str[start : start + 60].ljust(
                min(60, max_len - start), "-"
            )
            out.append(f"{r.name.ljust(name_w)}{chunk}")
        out.append("")
    return "\n".join(out)


def render_alignment_svg(
    records: list[SequenceRecord],
    seq_type: str = "DNA",
    shade_mode: str = "color",
    threshold: float = 0.7,
    reference_row: int | None = None,
) -> str:
    cw_cell, ch_cell, name_w = 12, 18, 180
    n_rows = len(records)
    n_cols = max((len(r) for r in records), default=0)
    svg_w = name_w + n_cols * cw_cell + 20
    svg_h = (n_rows + 1) * ch_cell + 20
    consensus, freqs = compute_consensus(records)
    palette = NUC_COLORS if seq_type == "DNA" else AA_COLORS
    mode = shade_mode.strip().lower()
    ref_rec = (
        records[reference_row]
        if (reference_row is not None and 0 <= reference_row < len(records))
        else None
    )

    lines = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}">']
    for r_idx, rec in enumerate(records):
        y = (r_idx + 1) * ch_cell
        lines.append(
            f'<text x="8" y="{y + 13}" font-family="sans-serif" font-size="11">{rec.name}</text>'
        )
        for c_idx, ch_val in enumerate(rec.seq):
            x = name_w + c_idx * cw_cell
            disp_ch = ch_val
            if mode == "identity":
                is_cons = (
                    c_idx < len(consensus)
                    and ch_val == consensus[c_idx]
                    and freqs[c_idx] >= threshold
                )
                bg = "#222222" if is_cons else "#ffffff"
                fg = "#ffffff" if bg == "#222222" else "#111111"
            elif mode.startswith("dot"):
                if ref_rec is not None:
                    ref_ch = ref_rec.seq[c_idx] if c_idx < len(ref_rec) else None
                    is_match = (
                        r_idx != reference_row
                        and ch_val not in ("-", ".", " ")
                        and ref_ch not in (None, "-", ".", " ")
                        and ch_val == ref_ch
                    )
                else:
                    cons_ch = consensus[c_idx] if c_idx < len(consensus) else None
                    is_match = (
                        ch_val not in ("-", ".", " ")
                        and cons_ch not in (None, "-", ".", " ")
                        and ch_val == cons_ch
                    )
                if is_match:
                    disp_ch = "."
                    bg, fg = "#ffffff", "#757575"
                else:
                    bg, fg = palette.get(ch_val, ("#ffffff", "#212121"))
            else:
                bg, fg = palette.get(ch_val, ("#ffffff", "#212121"))
            lines.append(
                f'<rect x="{x}" y="{y}" width="{cw_cell}" height="{ch_cell}" fill="{bg}"/>'
            )
            lines.append(
                f'<text x="{x + cw_cell / 2}" y="{y + 13}" text-anchor="middle" '
                f'font-family="monospace" font-size="11" fill="{fg}">{disp_ch}</text>'
            )
    lines.append("</svg>")
    return "\n".join(lines) + "\n"
