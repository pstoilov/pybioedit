"""Paginated vector SVG graphics export for multiple sequence alignments."""

from __future__ import annotations

from dataclasses import dataclass
from html import escape
from pathlib import Path

from ..config.themes import AA_COLOR_SCHEMES, NUC_COLOR_SCHEMES
from ..models import SequenceRecord
from ..models.analysis import (
    compute_consensus,
    compute_conservation_scores,
    identity_gradient_bin,
)
from .sequence_export import PageSetup

_GAP_CHARS = {"-", "."}

# Binned shading ramps (light-theme publication palette)
_IDENTITY_SHADE_RAMP: tuple[tuple[str, str], ...] = (
    ("#ffffff", "#263238"),  # bin 0 (below threshold)
    ("#cfd8dc", "#1b2631"),  # bin 1
    ("#90a4ae", "#ffffff"),  # bin 2
    ("#546e7a", "#ffffff"),  # bin 3
    ("#263238", "#ffffff"),  # bin 4 (100% conserved)
)

_CONSERVATION_SHADE_RAMP: tuple[tuple[str, str], ...] = (
    ("#ffffff", "#263238"),
    ("#e0f2f1", "#1b2631"),
    ("#80cbc4", "#1b2631"),
    ("#26a69a", "#ffffff"),
    ("#00695c", "#ffffff"),
)


@dataclass
class AlignmentGraphicOptions:
    """Configuration for wrapped, publication-grade multiple alignment graphic export."""

    seq_type: str = "DNA"  # "DNA" | "PROTEIN"
    shade_mode: str = "Color"  # "Color" | "Identity" | "Conservation" | "Dots"
    consensus_threshold: float = 0.70
    reference_row: int | None = None
    block_size: int = 10
    blocks_per_line: int | None = None  # None = dynamically fill page width
    font_size: float = 9.0
    font_family: str = "Courier New"
    show_ruler: bool = True
    show_seq_positions: bool = True
    show_consensus: bool = True
    title: str = ""
    nuc_colors: dict[str, tuple[str, str]] | None = None
    aa_colors: dict[str, tuple[str, str]] | None = None

    @property
    def cols_per_line(self) -> int:
        bs = max(5, int(self.block_size))
        bpl = max(1, int(self.blocks_per_line or 6))
        return bs * bpl


def compute_line_ungapped_bounds(
    seq_str: str,
    start_col: int,
    end_col: int,
) -> tuple[int | None, int | None]:
    """Return 1-based ungapped `(first_pos, last_pos)` for `seq_str[start_col:end_col]`.

    Returns `(None, None)` if the slice contains only gaps or is past the end of `seq_str`.
    """
    n = len(seq_str)
    s_col = max(0, min(start_col, n))
    e_col = max(s_col, min(end_col, n))
    ungapped_before = sum(1 for ch in seq_str[:s_col] if ch not in _GAP_CHARS)
    first_pos: int | None = None
    last_pos: int | None = None
    cur = ungapped_before
    for ch in seq_str[s_col:e_col]:
        if ch not in _GAP_CHARS:
            cur += 1
            if first_pos is None:
                first_pos = cur
            last_pos = cur
    return first_pos, last_pos


def _column_residue_frequencies(records: list[SequenceRecord], max_cols: int) -> list[dict[str, float]]:
    freqs: list[dict[str, float]] = []
    for c in range(max_cols):
        counts: dict[str, int] = {}
        non_gap = 0
        for rec in records:
            ch = rec.seq[c].upper() if c < len(rec.seq) else "-"
            if ch not in _GAP_CHARS:
                counts[ch] = counts.get(ch, 0) + 1
                non_gap += 1
        if non_gap > 0:
            freqs.append({k: v / non_gap for k, v in counts.items()})
        else:
            freqs.append({})
    return freqs



def _blend_hex(bg_hex: str, fg_hex: str, alpha: float) -> str:
    """Blend `fg_hex` over `bg_hex` with weight `alpha` in [0, 1]."""
    def _parse(h: str) -> tuple[int, int, int]:
        s = (h or "").strip().lstrip("#")
        if len(s) == 3:
            s = "".join(c * 2 for c in s)
        if len(s) != 6:
            return (255, 255, 255)
        try:
            return (int(s[0:2], 16), int(s[2:4], 16), int(s[4:6], 16))
        except ValueError:
            return (255, 255, 255)

    a = max(0.0, min(1.0, float(alpha)))
    r0, g0, b0 = _parse(bg_hex)
    r1, g1, b1 = _parse(fg_hex)
    r = int(round(r0 * (1.0 - a) + r1 * a))
    g = int(round(g0 * (1.0 - a) + g1 * a))
    b = int(round(b0 * (1.0 - a) + b1 * a))
    return f"#{r:02x}{g:02x}{b:02x}"


def _resolve_cell_style(
    ch: str,
    col_idx: int,
    ref_ch: str,
    col_freq: dict[str, float],
    cons_score: float,
    options: AlignmentGraphicOptions,
    palette: dict[str, tuple[str, str]],
) -> tuple[str, str, str]:
    """Return `(display_char, bg_hex, fg_hex)` for one alignment cell."""
    up = ch.upper()
    mode = (options.shade_mode or "Color").strip()

    if up in _GAP_CHARS:
        return "-", "#ffffff", "#90a4ae"

    if mode == "Dots":
        if ref_ch and ref_ch not in _GAP_CHARS and up == ref_ch.upper():
            return ".", "#ffffff", "#546e7a"
        bg, fg = palette.get(up, ("#ffffff", "#1b2631"))
        return up, bg, fg

    if mode == "Identity":
        freq = col_freq.get(up, 0.0)
        if ref_ch and ref_ch not in _GAP_CHARS and up != ref_ch.upper():
            return up, "#ffffff", "#263238"
        b = identity_gradient_bin(freq, options.consensus_threshold, num_bins=4)
        idx = max(0, min(len(_IDENTITY_SHADE_RAMP) - 1, b))
        bg, fg = _IDENTITY_SHADE_RAMP[idx]
        return up, bg, fg

    if mode == "Conservation":
        min_score = float(options.consensus_threshold) * 10.0
        if cons_score >= min_score and cons_score > 0:
            base_bg, base_fg = palette.get(up, ("#ffffff", "#263238"))
            tint_hex = base_bg if base_bg.lower() != "#ffffff" else base_fg
            if tint_hex.lower() in ("#ffffff", "#263238", "#000000", "#1b2631"):
                tint_hex = "#f9a825"
            alpha = max(0.20, min(1.0, float(cons_score) / 11.0))
            blended_bg = _blend_hex("#ffffff", tint_hex, alpha)
            fg = "#ffffff" if (base_bg.lower() == "#ffffff" and alpha >= 0.65) else (base_fg if alpha >= 0.55 else "#263238")
            return up, blended_bg, fg
        return up, "#ffffff", "#263238"

    # Default: "Color"
    bg, fg = palette.get(up, ("#ffffff", "#1b2631"))
    return up, bg, fg


def render_alignment_graphic_svg_pages(
    records: list[SequenceRecord],
    options: AlignmentGraphicOptions | None = None,
    page: PageSetup | None = None,
) -> list[str]:
    """Render a multiple sequence alignment into paginated vector SVG strings."""
    opts = options or AlignmentGraphicOptions()
    pg = page or PageSetup()
    page_w, page_h = pg.page_size_pt()
    margin = float(getattr(pg, 'margin_pt', 36.0))
    left_m = margin
    top_m = margin
    right_m = margin
    bottom_m = margin

    if not records:
        return [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{page_w:.1f}" height="{page_h:.1f}" '
            f'viewBox="0 0 {page_w:.1f} {page_h:.1f}">'
            f'<rect width="100%" height="100%" fill="#ffffff"/>'
            f'<text x="{left_m:.1f}" y="{top_m + 20:.1f}" font-family="sans-serif" font-size="11" fill="#607d8b">'
            f"No sequences to export.</text></svg>"
        ]

    max_cols = max((len(r.seq) for r in records), default=0)
    seq_strs = ["".join(r.seq) for r in records]
    cons_raw = compute_consensus(records)
    consensus = cons_raw[0] if isinstance(cons_raw, tuple) else cons_raw
    col_freqs = _column_residue_frequencies(records, max_cols)
    cons_scores = compute_conservation_scores(records)

    ref_idx = opts.reference_row
    if ref_idx is not None and not (0 <= ref_idx < len(records)):
        ref_idx = None

    if opts.seq_type.upper() in ("PROTEIN", "AA"):
        palette = opts.aa_colors or AA_COLOR_SCHEMES["ClustalX / Chemical"]
    else:
        palette = opts.nuc_colors or NUC_COLOR_SCHEMES["ABI Sanger"]

    font_sz = max(6.0, float(opts.font_size))
    char_w = font_sz * 0.66
    row_h = font_sz * 1.48
    block_size = max(5, int(opts.block_size))
    block_gap = char_w * 0.85

    max_name_chars = min(22, max(8, max(len(r.name) for r in records)))
    name_col_w = max_name_chars * (font_sz * 0.60) + 10.0
    pos_digits = max(4, len(str(max(1, max_cols))))
    pos_col_w = (pos_digits * (font_sz * 0.60) + 8.0) if opts.show_seq_positions else 0.0

    usable_w = max(120.0, page_w - left_m - right_m)
    seq_area_w = max(60.0, usable_w - name_col_w - (2.0 * pos_col_w if opts.show_seq_positions else 0.0) - 8.0)

    # Dynamically fit 10-residue blocks to fill the page width (or cap at explicit blocks_per_line)
    one_block_w = block_size * char_w + block_gap
    max_fit_blocks = max(1, int((seq_area_w + block_gap) // one_block_w))
    if opts.blocks_per_line is None:
        blocks_per_line = max_fit_blocks
    else:
        blocks_per_line = max(1, min(int(opts.blocks_per_line), max_fit_blocks))
    cols_per_line = blocks_per_line * block_size

    # Height of one wrapped alignment block
    ruler_h = (row_h * 1.15) if opts.show_ruler else 0.0
    cons_h = (row_h * 1.10) if opts.show_consensus else 0.0
    block_total_h = ruler_h + len(records) * row_h + cons_h + 14.0

    header_h = 24.0 if opts.title.strip() else 8.0
    footer_h = 18.0
    avail_h = max(block_total_h, page_h - top_m - bottom_m - header_h - footer_h)
    blocks_per_page = max(1, int(avail_h // block_total_h))

    all_starts = list(range(0, max(1, max_cols), cols_per_line))
    pages_chunks = [
        all_starts[i : i + blocks_per_page]
        for i in range(0, len(all_starts), blocks_per_page)
    ]
    total_pages = len(pages_chunks)

    seq_x0 = left_m + name_col_w + pos_col_w
    font_css = escape(opts.font_family or "Courier New")

    svg_pages: list[str] = []
    for p_idx, block_starts in enumerate(pages_chunks, start=1):
        elems: list[str] = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{page_w:.1f}" height="{page_h:.1f}" '
            f'viewBox="0 0 {page_w:.1f} {page_h:.1f}">',
            f'<rect width="100%" height="100%" fill="#ffffff"/>',
        ]
        if opts.title.strip():
            elems.append(
                f'<text x="{left_m:.1f}" y="{top_m + 14:.1f}" font-family="sans-serif" '
                f'font-size="{font_sz + 2.5:.1f}" font-weight="bold" fill="#1b2631">'
                f"{escape(opts.title.strip())}</text>"
            )

        cur_y = top_m + header_h
        for start_col in block_starts:
            end_col = min(max_cols, start_col + cols_per_line)
            n_cols_here = max(0, end_col - start_col)

            def _x_for_offset(off: int) -> float:
                blk = off // block_size
                return seq_x0 + off * char_w + blk * block_gap

            # 1. Alignment position ruler (counting alignment columns across 10-base blocks)
            if opts.show_ruler:
                ruler_y = cur_y + row_h * 0.78
                for off in range(0, n_cols_here, block_size):
                    aln_pos = start_col + off + 1
                    rx = _x_for_offset(off)
                    elems.append(
                        f'<text x="{rx:.1f}" y="{ruler_y:.1f}" font-family="{font_css}, monospace" '
                        f'font-size="{max(6.0, font_sz - 1.2):.1f}" fill="#546e7a">{aln_pos}</text>'
                    )
                    elems.append(
                        f'<line x1="{rx + char_w * 0.5:.1f}" y1="{ruler_y + 2.0:.1f}" '
                        f'x2="{rx + char_w * 0.5:.1f}" y2="{cur_y + ruler_h - 1.0:.1f}" '
                        f'stroke="#90a4ae" stroke-width="0.8"/>'
                    )
                cur_y += ruler_h

            # 2. Sequence rows
            for r_idx, rec in enumerate(records):
                ry = cur_y
                text_y = ry + row_h * 0.74
                disp_name = rec.name if len(rec.name) <= max_name_chars else (rec.name[: max_name_chars - 1] + "…")
                elems.append(
                    f'<text x="{left_m:.1f}" y="{text_y:.1f}" font-family="sans-serif" '
                    f'font-size="{font_sz:.1f}" fill="#1b2631">{escape(disp_name)}</text>'
                )

                start_pos, end_pos = compute_line_ungapped_bounds(seq_strs[r_idx], start_col, end_col)
                if opts.show_seq_positions:
                    s_lbl = str(start_pos) if start_pos is not None else "-"
                    elems.append(
                        f'<text x="{seq_x0 - 5.0:.1f}" y="{text_y:.1f}" text-anchor="end" '
                        f'font-family="{font_css}, monospace" font-size="{max(6.0, font_sz - 1.0):.1f}" '
                        f'fill="#607d8b">{s_lbl}</text>'
                    )

                for off in range(n_cols_here):
                    c = start_col + off
                    ch = rec.seq[c] if c < len(rec.seq) else "-"
                    if ref_idx is not None:
                        ref_ch = records[ref_idx].seq[c] if c < len(records[ref_idx].seq) else "-"
                    else:
                        ref_ch = consensus[c] if c < len(consensus) else "-"
                    disp_ch, bg_hex, fg_hex = _resolve_cell_style(
                        ch=ch,
                        col_idx=c,
                        ref_ch=ref_ch,
                        col_freq=col_freqs[c] if c < len(col_freqs) else {},
                        cons_score=cons_scores[c] if c < len(cons_scores) else 0.0,
                        options=opts,
                        palette=palette,
                    )
                    cx = _x_for_offset(off)
                    if bg_hex.lower() != "#ffffff":
                        elems.append(
                            f'<rect x="{cx:.1f}" y="{ry + 0.5:.1f}" width="{char_w:.1f}" '
                            f'height="{row_h - 1.0:.1f}" fill="{bg_hex}"/>'
                        )
                    elems.append(
                        f'<text x="{cx + char_w * 0.5:.1f}" y="{text_y:.1f}" text-anchor="middle" '
                        f'font-family="{font_css}, monospace" font-size="{font_sz:.1f}" '
                        f'font-weight="bold" fill="{fg_hex}">{escape(disp_ch)}</text>'
                    )

                if opts.show_seq_positions:
                    e_lbl = str(end_pos) if end_pos is not None else "-"
                    right_x = _x_for_offset(max(0, n_cols_here - 1)) + char_w + 5.0
                    elems.append(
                        f'<text x="{right_x:.1f}" y="{text_y:.1f}" text-anchor="start" '
                        f'font-family="{font_css}, monospace" font-size="{max(6.0, font_sz - 1.0):.1f}" '
                        f'fill="#607d8b">{e_lbl}</text>'
                    )

                cur_y += row_h

            # 3. Optional consensus row
            if opts.show_consensus:
                cy = cur_y + row_h * 0.78
                elems.append(
                    f'<text x="{left_m:.1f}" y="{cy:.1f}" font-family="sans-serif" '
                    f'font-size="{max(6.0, font_sz - 0.5):.1f}" font-style="italic" fill="#455a64">Consensus</text>'
                )
                for off in range(n_cols_here):
                    c = start_col + off
                    c_ch = consensus[c] if c < len(consensus) else " "
                    cx = _x_for_offset(off)
                    elems.append(
                        f'<text x="{cx + char_w * 0.5:.1f}" y="{cy:.1f}" text-anchor="middle" '
                        f'font-family="{font_css}, monospace" font-size="{font_sz:.1f}" '
                        f'fill="#455a64">{escape(c_ch)}</text>'
                    )
                cur_y += cons_h

            cur_y += 14.0

        # Footer
        elems.append(
            f'<text x="{page_w - right_m:.1f}" y="{page_h - bottom_m + 10:.1f}" text-anchor="end" '
            f'font-family="sans-serif" font-size="8" fill="#78909c">'
            f"PyBioEdit ({escape(opts.shade_mode)}) — Page {p_idx} / {total_pages}</text>"
        )
        elems.append("</svg>")
        svg_pages.append("\n".join(elems))

    return svg_pages


def render_alignment_graphic_svg(
    records: list[SequenceRecord],
    options: AlignmentGraphicOptions | None = None,
    page: PageSetup | None = None,
) -> str:
    """Return the first page SVG of the rendered multiple alignment graphic."""
    pages = render_alignment_graphic_svg_pages(records, options=options, page=page)
    return pages[0] if pages else ""


def export_alignment_graphic_svg(
    path: str | Path,
    records: list[SequenceRecord],
    options: AlignmentGraphicOptions | None = None,
    page: PageSetup | None = None,
) -> list[Path]:
    """Write alignment SVG page(s) to disk. Multi-page exports write `<stem>_page1.svg`, etc."""
    target = Path(path)
    pages = render_alignment_graphic_svg_pages(records, options=options, page=page)
    written: list[Path] = []
    if len(pages) == 1:
        target.write_text(pages[0], encoding="utf-8")
        written.append(target)
    else:
        for idx, svg in enumerate(pages, start=1):
            p = target.with_name(f"{target.stem}_page{idx}{target.suffix or '.svg'}")
            p.write_text(svg, encoding="utf-8")
            written.append(p)
    return written
