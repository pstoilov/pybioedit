"""Page-scaled vector SVG, vector PDF, and raster PNG rendering for annotated sequences."""

from __future__ import annotations

from dataclasses import dataclass, field
import html
import importlib.util
import re
import io
from pathlib import Path
from typing import Literal
from xml.sax.saxutils import escape as xml_escape
import zlib

from ..constants import AA_COLORS, NUC_COLORS
from ..models import SequenceAnnotation, SequenceRecord, compute_annotated_translations

PagePresetName = Literal["US Letter", "A4", "Legal", "A3", "Custom"]
OrientationType = Literal["portrait", "landscape"]
UnitType = Literal["in", "mm", "pt"]

PAGE_PRESETS_PT: dict[str, tuple[float, float]] = {
    "US Letter": (612.0, 792.0),
    "A4": (595.28, 841.89),
    "Legal": (612.0, 1008.0),
    "A3": (841.89, 1190.55),
}


def _unit_to_pt(value: float, unit: str) -> float:
    u = (unit or "pt").lower()
    if u == "in":
        return float(value) * 72.0
    if u == "mm":
        return float(value) * (72.0 / 25.4)
    return float(value)


@dataclass
class PageSetup:
    """Target print/export page geometry, sequence box bounds, and scale settings."""

    preset: PagePresetName = "US Letter"
    orientation: OrientationType = "portrait"
    custom_width: float = 8.5
    custom_height: float = 11.0
    custom_unit: UnitType = "in"
    margin_pt: float = 36.0
    dpi: int = 150
    fit_to_page: bool = True
    # Optional sequence box width/height on the page (in `box_unit`); None uses full printable area.
    box_width: float | None = None
    box_height: float | None = None
    box_unit: UnitType = "in"

    def page_size_pt(self) -> tuple[float, float]:
        if self.preset in PAGE_PRESETS_PT:
            w_pt, h_pt = PAGE_PRESETS_PT[self.preset]
        else:
            w_pt = max(72.0, _unit_to_pt(self.custom_width, self.custom_unit))
            h_pt = max(72.0, _unit_to_pt(self.custom_height, self.custom_unit))

        if self.orientation == "landscape":
            return (max(w_pt, h_pt), min(w_pt, h_pt))
        return (min(w_pt, h_pt), max(w_pt, h_pt))

    def printable_area_pt(self) -> tuple[float, float]:
        pw, ph = self.page_size_pt()
        m = max(0.0, float(self.margin_pt))
        return (max(36.0, pw - 2.0 * m), max(36.0, ph - 2.0 * m))

    def sequence_box_pt(self) -> tuple[float, float]:
        """Return (box_w_pt, box_h_pt) for the sequence region inside the printable page."""
        avail_w, avail_h = self.printable_area_pt()
        if self.box_width is not None:
            bw = max(72.0, min(avail_w, _unit_to_pt(self.box_width, self.box_unit)))
        else:
            bw = avail_w
        if self.box_height is not None:
            bh = max(72.0, min(avail_h, _unit_to_pt(self.box_height, self.box_unit)))
        else:
            bh = avail_h
        return (bw, bh)


def compute_box_residues_per_line(
    box_width_pt: float,
    char_w: float = 11.0,
    block_size: int = 10,
    block_gap: float = 10.0,
    coord_pad_pt: float = 84.0,
    min_nt: int = 10,
    max_nt: int = 150,
) -> int:
    """Compute line wrap in chunks of `block_size` (10 nt) fitting a target page sequence-box width."""
    bsz = max(1, int(block_size))
    usable = max(bsz * char_w, float(box_width_pt) - float(coord_pad_pt))
    block_unit_w = bsz * max(1.0, float(char_w)) + float(block_gap)
    blocks = max(1, int(usable // block_unit_w))
    return max(min_nt, min(max_nt, blocks * bsz))


@dataclass
class SequenceGraphicOptions:
    """Visual layout, font/feature scale, and feature visibility parameters."""

    residues_per_line: int = 50
    block_size: int = 10
    size_scale: float = 1.0          # Controls font, base cell, and feature track size
    char_w: float = 11.0
    seq_h: float = 19.0
    block_gap: float = 10.0
    ruler_h: float = 20.0
    track_h: float = 15.0
    track_gap: float = 2.0
    line_bottom_pad: float = 12.0
    left_margin: float = 52.0
    right_margin: float = 52.0
    hidden_annotation_indices: set[int] = field(default_factory=set)
    is_protein: bool = False
    show_header: bool = True
    show_annotated_translations: bool = False

    def scaled_metrics(self) -> dict[str, float]:
        s = max(0.5, min(2.5, float(self.size_scale)))
        return {
            "char_w": self.char_w * s,
            "seq_h": self.seq_h * s,
            "block_gap": self.block_gap * s,
            "ruler_h": self.ruler_h * s,
            "track_h": self.track_h * s,
            "track_gap": self.track_gap * s,
            "line_bottom_pad": self.line_bottom_pad * s,
            "left_margin": self.left_margin * s,
            "right_margin": self.right_margin * s,
            "font_sz": max(7.0, min(18.0, self.seq_h * s * 0.62)),
            "ann_font_sz": max(6.5, min(14.0, self.track_h * s * 0.56)),
        }


def _normalize_hex(color_str: str | None, fallback: str = "#1565c0") -> str:
    raw = (color_str or "").strip()
    if len(raw) == 7 and raw.startswith("#"):
        try:
            int(raw[1:], 16)
            return raw.lower()
        except ValueError:
            pass
    return fallback


def _hex_to_rgb_int(hex_color: str) -> tuple[int, int, int]:
    h = _normalize_hex(hex_color).lstrip("#")
    return (int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16))


def _hex_to_rgb_float(hex_color: str) -> tuple[float, float, float]:
    r, g, b = _hex_to_rgb_int(hex_color)
    return (r / 255.0, g / 255.0, b / 255.0)


def _contrast_text_hex(bg_hex: str) -> str:
    r, g, b = _hex_to_rgb_int(bg_hex)
    lum = 0.299 * r + 0.587 * g + 0.114 * b
    return "#111111" if lum > 168 else "#ffffff"


def _readable_on_white_hex(hex_color: str) -> str:
    """Darken overly light/pastel feature colors (like SnapGene #ccffcc) so text is legible on white."""
    r, g, b = _hex_to_rgb_int(hex_color)
    lum = 0.299 * r + 0.587 * g + 0.114 * b
    if lum <= 150:
        return _normalize_hex(hex_color)
    scale = 120.0 / max(1.0, lum)
    nr = max(0, min(255, int(round(r * scale))))
    ng = max(0, min(255, int(round(g * scale))))
    nb = max(0, min(255, int(round(b * scale))))
    return f"#{nr:02x}{ng:02x}{nb:02x}"


def _visible_annotations(
    record: SequenceRecord, hidden_indices: set[int]
) -> list[tuple[int, SequenceAnnotation]]:
    return [
        (idx, ann)
        for idx, ann in enumerate(record.annotations)
        if idx not in hidden_indices
    ]


def _pack_line_lanes(
    vis_anns: list[tuple[int, SequenceAnnotation]],
    seq_len: int,
    line_start_1: int,
    line_end_1: int,
) -> list[tuple[int, SequenceAnnotation, list[tuple[int, int]]]]:
    items: list[tuple[SequenceAnnotation, list[tuple[int, int]], int, int]] = []
    for _idx, ann in vis_anns:
        segs = ann.resolved_segments(seq_len)
        if not segs:
            continue
        f_min = segs[0][0]
        f_max = segs[-1][1]
        if f_max < line_start_1 or f_min > line_end_1:
            continue
        items.append((ann, segs, max(line_start_1, f_min), min(line_end_1, f_max)))

    lane_ends: list[int] = []
    placed: list[tuple[int, SequenceAnnotation, list[tuple[int, int]]]] = []
    for ann, segs, span_s, span_e in items:
        chosen = None
        for li, last_e in enumerate(lane_ends):
            if span_s > last_e:
                chosen = li
                lane_ends[li] = span_e
                break
        if chosen is None:
            chosen = len(lane_ends)
            lane_ends.append(span_e)
        placed.append((chosen, ann, segs))
    return placed


@dataclass
class _ScenePrimitives:
    width: float
    height: float
    rects: list[tuple[float, float, float, float, str, str, float]] = field(default_factory=list)
    polygons: list[tuple[list[tuple[float, float]], str, str, float]] = field(default_factory=list)
    lines: list[tuple[float, float, float, float, str, float, bool]] = field(default_factory=list)
    texts: list[tuple[float, float, str, float, str, str, bool]] = field(default_factory=list)




def sanitize_description_text(raw: str | None) -> str:
    """Strip HTML tags/entities and normalize whitespace in sequence descriptions."""
    if not raw:
        return ""
    unescaped = html.unescape(str(raw))
    no_tags = re.sub(r"<[^>]+>", " ", unescaped)
    return re.sub(r"\s+", " ", no_tags).strip()


def wrap_description_lines(text: str, max_width_pt: float, font_size: float) -> list[str]:
    """Wrap plain description text cleanly into lines fitting within `max_width_pt`."""
    cleaned = sanitize_description_text(text)
    if not cleaned:
        return []
    avg_char_w = max(4.2, font_size * 0.56)
    max_chars = max(12, int((max_width_pt - 8.0) // avg_char_w))
    words = cleaned.split(" ")
    lines: list[str] = []
    cur = ""
    for w in words:
        if not w:
            continue
        if len(w) > max_chars:
            if cur:
                lines.append(cur)
                cur = ""
            for i in range(0, len(w), max_chars):
                lines.append(w[i : i + max_chars])
            continue
        candidate = f"{cur} {w}".strip() if cur else w
        if len(candidate) <= max_chars:
            cur = candidate
        else:
            if cur:
                lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    return lines


def _build_sequence_scene(
    record: SequenceRecord,
    opts: SequenceGraphicOptions,
) -> _ScenePrimitives:
    seq = record.seq
    n = len(seq)
    m = opts.scaled_metrics()
    font_sz = m["font_sz"]
    char_w = max(m["char_w"], font_sz * 0.85 + 3.0)
    seq_h = m["seq_h"]
    block_gap = m["block_gap"]
    track_h = m["track_h"]
    track_gap = m["track_gap"]
    line_bottom_pad = m["line_bottom_pad"]
    ann_font_sz = m["ann_font_sz"]
    lbl_fsz = max(6.5, min(11.0, 7.5 * opts.size_scale))
    # Guarantee vertical clearance between ruler number baseline and tick tops/ruler line
    tick_max_h = max(5.0, 7.5 * max(0.8, opts.size_scale))
    ruler_h = max(m["ruler_h"], lbl_fsz + tick_max_h + 7.0)

    block_sz = max(1, int(opts.block_size))
    rpl = max(block_sz, (max(block_sz, int(opts.residues_per_line)) // block_sz) * block_sz)
    num_blocks = max(1, rpl // block_sz)

    coord_digits = max(2, len(str(max(1, n))))
    coord_fsz = max(7.0, min(12.0, 8.5 * opts.size_scale))
    coord_col_w = max(36.0, coord_digits * coord_fsz * 0.72 + 12.0)

    def base_x(offset_in_line: int) -> float:
        blk = offset_in_line // block_sz
        return coord_col_w + offset_in_line * char_w + blk * block_gap

    grid_span_w = rpl * char_w + (num_blocks - 1) * block_gap
    content_w = coord_col_w + grid_span_w + coord_col_w

    vis_anns = _visible_annotations(record, opts.hidden_annotation_indices)
    ann_trans_tracks = (
        compute_annotated_translations(record, hidden_indices=opts.hidden_annotation_indices)
        if (opts.show_annotated_translations and not opts.is_protein)
        else []
    )
    palette = AA_COLORS if (opts.is_protein or record.is_toggled_protein) else NUC_COLORS
    total_lines = max(1, (n + rpl - 1) // rpl)

    scene = _ScenePrimitives(width=content_w, height=100.0)
    cur_y = 16.0

    if opts.show_header:
        title_str = f"{record.name} ({n} {'aa' if (opts.is_protein or record.is_toggled_protein) else 'bp'}, {record.topology})"
        scene.texts.append((coord_col_w, cur_y + 12.0, title_str, max(10.0, 12.5 * opts.size_scale), "#111111", "start", True))
        desc_fsz = max(8.0, 9.0 * opts.size_scale)
        desc_lines = wrap_description_lines(record.description, max_width_pt=(content_w - coord_col_w - 8.0), font_size=desc_fsz)
        if desc_lines:
            line_dy = desc_fsz * 1.35
            dy = cur_y + 26.0
            for d_line in desc_lines:
                scene.texts.append((coord_col_w, dy, d_line, desc_fsz, "#546e7a", "start", False))
                dy += line_dy
            cur_y = dy + 6.0
        else:
            cur_y += 24.0

    for line_idx in range(total_lines):
        line_start_0 = line_idx * rpl
        line_end_0 = min(n, line_start_0 + rpl)
        line_count = max(0, line_end_0 - line_start_0)
        line_start_1 = line_start_0 + 1
        line_end_1 = line_end_0

        tick_top_y = cur_y + lbl_fsz + 3.0
        th_10 = max(5.0, 7.5 * max(0.8, opts.size_scale))
        th_5 = max(3.5, 4.5 * max(0.8, opts.size_scale))
        th_1 = max(2.0, 2.0 * max(0.8, opts.size_scale))
        ruler_base = tick_top_y + th_10
        tick_count = line_count if line_count > 0 else 1
        scene.lines.append((base_x(0), ruler_base, base_x(tick_count - 1) + char_w, ruler_base, "#78909c", 0.9, False))

        last_label_right_x = -1e9
        lbl_y = cur_y + lbl_fsz
        for off in range(line_count):
            pos_1 = line_start_0 + off + 1
            cx = base_x(off) + char_w / 2.0
            if pos_1 % 10 == 0:
                lbl_txt = str(pos_1)
                est_w = len(lbl_txt) * lbl_fsz * 0.65 + 4.0
                if (cx - est_w / 2.0) > last_label_right_x:
                    scene.texts.append((cx, lbl_y, lbl_txt, lbl_fsz, "#263238", "middle", False))
                    last_label_right_x = cx + est_w / 2.0
                th = th_10
            elif pos_1 % 5 == 0:
                th = th_5
            else:
                th = th_1
            scene.lines.append((cx, ruler_base - th, cx, ruler_base, "#546e7a", 0.8, False))

        cur_y = ruler_base + 4.0

        placed_anns = (
            _pack_line_lanes(vis_anns, n, line_start_1, line_end_1)
            if line_count > 0
            else []
        )
        num_lanes = max((item[0] + 1 for item in placed_anns), default=0)
        tracks_top = cur_y
        if num_lanes > 0:
            for lane_i, ann, segs in placed_anns:
                visual_row = (num_lanes - 1) - lane_i
                ty0 = tracks_top + visual_row * (track_h + track_gap)
                ty1 = ty0 + track_h
                mid_ty = (ty0 + ty1) / 2.0

                feat_s1 = segs[0][0]
                feat_e1 = segs[-1][1]
                f_color = _normalize_hex(ann.color, "#1565c0")
                t_color = _contrast_text_hex(f_color)

                vis_s = max(line_start_1, feat_s1)
                vis_e = min(line_end_1, feat_e1)
                if len(segs) > 1 and vis_s <= vis_e:
                    cx0 = base_x(vis_s - line_start_1)
                    cx1 = base_x(vis_e - line_start_1) + char_w
                    scene.lines.append((cx0, mid_ty, cx1, mid_ty, f_color, 1.4, True))

                labeled = False
                for seg_s, seg_e in segs:
                    sc = max(line_start_1, seg_s)
                    ec = min(line_end_1, seg_e)
                    if sc > ec:
                        continue
                    cur_p = sc
                    while cur_p <= ec:
                        off_s = cur_p - line_start_1
                        blk_end_off = min(
                            ec - line_start_1,
                            ((off_s // block_sz) + 1) * block_sz - 1,
                        )
                        sub_s1 = line_start_1 + off_s
                        sub_e1 = line_start_1 + blk_end_off
                        bx0 = base_x(off_s)
                        bx1 = base_x(blk_end_off) + char_w

                        pt_left = ann.strand == "-" and (sub_s1 == feat_s1)
                        pt_right = ann.strand == "+" and (sub_e1 == feat_e1)
                        tip_w = min(7.0, max(3.5, (bx1 - bx0) * 0.42))

                        if pt_right and (bx1 - bx0) > tip_w:
                            poly = [
                                (bx0, ty0),
                                (bx1 - tip_w, ty0),
                                (bx1, mid_ty),
                                (bx1 - tip_w, ty1),
                                (bx0, ty1),
                            ]
                        elif pt_left and (bx1 - bx0) > tip_w:
                            poly = [
                                (bx0, mid_ty),
                                (bx0 + tip_w, ty0),
                                (bx1, ty0),
                                (bx1, ty1),
                                (bx0 + tip_w, ty1),
                            ]
                        else:
                            poly = [(bx0, ty0), (bx1, ty0), (bx1, ty1), (bx0, ty1)]
                        scene.polygons.append((poly, f_color, "#212121", 0.35))

                        seg_w = bx1 - bx0
                        if not labeled and seg_w >= 24.0:
                            char_px = max(4.5, ann_font_sz * 0.62)
                            max_ch = int((seg_w - 8.0) // char_px)
                            if max_ch >= 2:
                                lbl = ann.label if len(ann.label) <= max_ch else ann.label[: max(1, max_ch - 1)] + "…"
                                scene.texts.append(
                                    ((bx0 + bx1) / 2.0, mid_ty + ann_font_sz * 0.34, lbl, ann_font_sz, t_color, "middle", True)
                                )
                                labeled = True
                        cur_p = sub_e1 + 1

            cur_y = tracks_top + num_lanes * (track_h + track_gap) + 2.0

        seq_y0 = cur_y
        seq_y1 = seq_y0 + seq_h
        base_y = seq_y0 + seq_h * 0.72

        if line_count > 0:
            scene.texts.append(
                (coord_col_w - 5.0, base_y, str(line_start_1), coord_fsz, "#37474f", "end", True)
            )
            for off in range(line_count):
                ch = seq[line_start_0 + off]
                x0 = base_x(off)
                bg, fg = palette.get(ch.upper(), ("#ffffff", "#212121"))
                scene.rects.append((x0, seq_y0, char_w, seq_h, bg, "#e0e0e0", 0.3))
                scene.texts.append(
                    (x0 + char_w / 2.0, base_y, ch, font_sz, fg, "middle", True)
                )
            back_x = base_x(line_count - 1) + char_w + 5.0
            scene.texts.append(
                (back_x, base_y, str(line_end_1), coord_fsz, "#37474f", "start", True)
            )

        cur_y = seq_y1
        if ann_trans_tracks and line_count > 0:
            tr_h = max(11.0, seq_h * 0.72)
            tr_fsz = max(6.5, font_sz * 0.82)
            line_end_0 = line_start_0 + line_count
            for tr in ann_trans_tracks:
                if not any(line_start_0 <= p < line_end_0 for p in tr.aa_by_pos):
                    continue
                tr_y0 = cur_y + 2.0
                tr_base_y = tr_y0 + tr_h * 0.78
                tr_col = _readable_on_white_hex(_normalize_hex(tr.color, "#1565c0"))
                short_lbl = tr.label[:10] + ("…" if len(tr.label) > 10 else "")
                scene.texts.append(
                    (coord_col_w - 5.0, tr_base_y, short_lbl, max(6.0, coord_fsz * 0.85), tr_col, "end", True)
                )
                for off in range(line_count):
                    aa = tr.aa_by_pos.get(line_start_0 + off)
                    if aa is not None:
                        x0 = base_x(off)
                        aa_col = "#c62828" if aa == "*" else tr_col
                        scene.texts.append(
                            (x0 + char_w / 2.0, tr_base_y, aa, tr_fsz, aa_col, "middle", True)
                        )
                cur_y = tr_y0 + tr_h
        cur_y += line_bottom_pad

    scene.height = max(80.0, cur_y + 8.0)
    return scene


def _compute_page_transform(
    scene: _ScenePrimitives,
    page: PageSetup,
) -> tuple[float, float, float, float, float]:
    pw, ph = page.page_size_pt()
    m = max(0.0, float(page.margin_pt))
    box_w, box_h = page.sequence_box_pt()

    sx = box_w / max(1.0, scene.width)
    sy = box_h / max(1.0, scene.height)
    scale = min(sx, sy) if page.fit_to_page else sx
    return pw, ph, m, m, scale


def _compute_page_bands_scene_units(
    scene: _ScenePrimitives,
    page: PageSetup,
) -> list[tuple[float, float, float]]:
    """Return list of (y_start_scene, band_height_scene, scale) for each page."""
    box_w, box_h = page.sequence_box_pt()
    sx = box_w / max(1.0, scene.width)
    if page.fit_to_page:
        sy = box_h / max(1.0, scene.height)
        sc = min(sx, sy)
        return [(0.0, scene.height, sc)]

    sc = min(1.0, sx) if scene.width > box_w else sx
    band_scene_h = max(24.0, box_h / max(0.05, sc))
    if scene.height <= band_scene_h:
        return [(0.0, band_scene_h, sc)]

    y_breaks: list[float] = [0.0]
    row_bottoms: list[float] = []
    for _x, y, _w, h, _fill, _stroke, _sw in scene.rects:
        row_bottoms.append(y + h + 8.0)
    for yb in sorted(set(row_bottoms)):
        if yb > y_breaks[-1] + 16.0:
            y_breaks.append(yb)
    y_breaks.append(scene.height)

    bands: list[tuple[float, float, float]] = []
    cur_start = 0.0
    while cur_start < scene.height - 1.0:
        target_end = cur_start + band_scene_h
        chosen_end = target_end
        for cand in y_breaks:
            if cur_start + 20.0 <= cand <= target_end:
                chosen_end = cand
        if chosen_end <= cur_start + 1.0:
            chosen_end = min(scene.height, target_end)
        bands.append((cur_start, max(24.0, chosen_end - cur_start), sc))
        cur_start = chosen_end
        if len(bands) > 500:
            break
    return bands


def render_annotated_sequence_svg(
    record: SequenceRecord,
    options: SequenceGraphicOptions | None = None,
    page: PageSetup | None = None,
) -> str:
    opts = options or SequenceGraphicOptions()
    pg = page or PageSetup()
    scene = _build_sequence_scene(record, opts)
    pw, ph, ox, oy, scale = _compute_page_transform(scene, pg)

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{pw:.2f}pt" height="{ph:.2f}pt" viewBox="0 0 {pw:.2f} {ph:.2f}">',
        f'  <rect x="0" y="0" width="{pw:.2f}" height="{ph:.2f}" fill="#ffffff"/>',
        f'  <g transform="translate({ox:.2f},{oy:.2f}) scale({scale:.5f})">',
    ]

    for x, y, w, h, fill, stroke, sw in scene.rects:
        lines.append(
            f'    <rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
            f'fill="{xml_escape(fill)}" stroke="{xml_escape(stroke)}" stroke-width="{sw:.2f}"/>'
        )
    for pts, fill, stroke, sw in scene.polygons:
        pts_str = " ".join(f"{px:.2f},{py:.2f}" for px, py in pts)
        lines.append(
            f'    <polygon points="{pts_str}" fill="{xml_escape(fill)}" '
            f'stroke="{xml_escape(stroke)}" stroke-width="{sw:.2f}"/>'
        )
    for x0, y0, x1, y1, stroke, sw, dashed in scene.lines:
        dash_attr = ' stroke-dasharray="3,2"' if dashed else ""
        lines.append(
            f'    <line x1="{x0:.2f}" y1="{y0:.2f}" x2="{x1:.2f}" y2="{y1:.2f}" '
            f'stroke="{xml_escape(stroke)}" stroke-width="{sw:.2f}"{dash_attr}/>'
        )
    for x, y, txt, fsz, color, anchor, bold in scene.texts:
        fw = ' font-weight="bold"' if bold else ""
        lines.append(
            f'    <text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" '
            f'font-family="Courier New, monospace" font-size="{fsz:.2f}"{fw} '
            f'fill="{xml_escape(color)}">{xml_escape(txt)}</text>'
        )

    lines.append("  </g>")
    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def _pdf_escape(text: str) -> str:
    ascii_txt = text.encode("latin-1", errors="replace").decode("latin-1")
    return ascii_txt.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")


def _build_pdf_page_stream(
    scene: _ScenePrimitives,
    pw: float,
    ph: float,
    ox: float,
    oy: float,
    box_w: float,
    box_h: float,
    scale: float,
    y_offset_scene: float = 0.0,
) -> bytes:
    def to_pdf_xy(sx: float, sy: float) -> tuple[float, float]:
        return (ox + sx * scale, ph - (oy + (sy - y_offset_scene) * scale))

    ops: list[str] = [
        "q",
        "1 1 1 rg",
        f"0 0 {pw:.2f} {ph:.2f} re f",
        # Clip to sequence box inside printable margins
        f"{ox:.2f} {ph - (oy + box_h):.2f} {box_w:.2f} {box_h:.2f} re W n",
    ]

    for x, y, w, h, fill, stroke, sw in scene.rects:
        if (y + h) < y_offset_scene - 6.0 or y > y_offset_scene + box_h + 6.0:
            continue
        rf, gf, bf = _hex_to_rgb_float(fill)
        rs, gs, bs = _hex_to_rgb_float(stroke)
        px0, py_top = to_pdf_xy(x, y)
        _, py_bot = to_pdf_xy(x, y + h)
        pw_r = w * scale
        ph_r = max(0.2, py_top - py_bot)
        ops.append(
            f"{rf:.3f} {gf:.3f} {bf:.3f} rg {rs:.3f} {gs:.3f} {bs:.3f} RG "
            f"{max(0.1, sw * scale):.2f} w {px0:.2f} {py_bot:.2f} {pw_r:.2f} {ph_r:.2f} re B"
        )

    for pts, fill, stroke, sw in scene.polygons:
        if not pts:
            continue
        ys = [py for _px, py in pts]
        if max(ys) < y_offset_scene - 6.0 or min(ys) > y_offset_scene + box_h + 6.0:
            continue
        rf, gf, bf = _hex_to_rgb_float(fill)
        rs, gs, bs = _hex_to_rgb_float(stroke)
        p0x, p0y = to_pdf_xy(pts[0][0], pts[0][1])
        path_cmds = [f"{p0x:.2f} {p0y:.2f} m"]
        for px_s, py_s in pts[1:]:
            px_p, py_p = to_pdf_xy(px_s, py_s)
            path_cmds.append(f"{px_p:.2f} {py_p:.2f} l")
        path_cmds.append("h B")
        ops.append(
            f"{rf:.3f} {gf:.3f} {bf:.3f} rg {rs:.3f} {gs:.3f} {bs:.3f} RG "
            f"{max(0.1, sw * scale):.2f} w " + " ".join(path_cmds)
        )

    for x0, y0, x1, y1, stroke, sw, dashed in scene.lines:
        if max(y0, y1) < y_offset_scene - 6.0 or min(y0, y1) > y_offset_scene + box_h + 6.0:
            continue
        rs, gs, bs = _hex_to_rgb_float(stroke)
        px0, py0 = to_pdf_xy(x0, y0)
        px1, py1 = to_pdf_xy(x1, y1)
        dash_cmd = "[3 2] 0 d" if dashed else "[] 0 d"
        ops.append(
            f"{rs:.3f} {gs:.3f} {bs:.3f} RG {max(0.1, sw * scale):.2f} w {dash_cmd} "
            f"{px0:.2f} {py0:.2f} m {px1:.2f} {py1:.2f} l S"
        )

    for x, y, txt, fsz, color, anchor, bold in scene.texts:
        if y < y_offset_scene - 10.0 or y > y_offset_scene + box_h + 14.0:
            continue
        rc, gc, bc = _hex_to_rgb_float(color)
        font_ref = "/F2" if bold else "/F1"
        eff_fsz = max(3.5, fsz * scale)
        est_w = len(txt) * eff_fsz * 0.60
        px, py = to_pdf_xy(x, y)
        if anchor == "middle":
            px -= est_w / 2.0
        elif anchor == "end":
            px -= est_w
        ops.append(
            f"BT {font_ref} {eff_fsz:.2f} Tf {rc:.3f} {gc:.3f} {bc:.3f} rg "
            f"{px:.2f} {py:.2f} Td ({_pdf_escape(txt)}) Tj ET"
        )

    ops.append("Q")
    return ("\n".join(ops) + "\n").encode("latin-1", errors="replace")


def render_annotated_sequence_pdf_bytes(
    record: SequenceRecord,
    options: SequenceGraphicOptions | None = None,
    page: PageSetup | None = None,
) -> bytes:
    """Render annotated sequence graphic as a 1-page or multi-page vector PDF 1.4 document."""
    opts = options or SequenceGraphicOptions()
    pg = page or PageSetup()
    scene = _build_sequence_scene(record, opts)
    pw, ph, ox, oy, fit_scale = _compute_page_transform(scene, pg)
    box_w, box_h = pg.sequence_box_pt()

    bands = _compute_page_bands_scene_units(scene, pg)
    page_slices = [(y_s, sc) for y_s, _bh, sc in bands]

    # Object numbering:
    # 1: Catalog, 2: Pages
    # For page i (0..K-1): page_obj = 3 + 2*i, content_obj = 4 + 2*i
    # Fonts: F1 = 3 + 2*K, F2 = 4 + 2*K
    k_pages = len(page_slices)
    f1_obj = 3 + 2 * k_pages
    f2_obj = 4 + 2 * k_pages
    kids_refs = " ".join(f"{3 + 2 * i} 0 R" for i in range(k_pages))

    objs_map: dict[int, bytes] = {
        1: b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n",
        2: f"2 0 obj\n<< /Type /Pages /Kids [{kids_refs}] /Count {k_pages} >>\nendobj\n".encode("ascii"),
        f1_obj: f"{f1_obj} 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Courier >>\nendobj\n".encode("ascii"),
        f2_obj: f"{f2_obj} 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Courier-Bold >>\nendobj\n".encode("ascii"),
    }

    for i, (y_off, sc) in enumerate(page_slices):
        p_id = 3 + 2 * i
        c_id = 4 + 2 * i
        stream_b = _build_pdf_page_stream(scene, pw, ph, ox, oy, box_w, box_h, sc, y_offset_scene=y_off)
        objs_map[p_id] = (
            f"{p_id} 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {pw:.2f} {ph:.2f}] "
            f"/Resources << /Font << /F1 {f1_obj} 0 R /F2 {f2_obj} 0 R >> >> /Contents {c_id} 0 R >>\nendobj\n"
        ).encode("ascii")
        objs_map[c_id] = (
            f"{c_id} 0 obj\n<< /Length {len(stream_b)} >>\nstream\n".encode("ascii")
            + stream_b
            + b"endstream\nendobj\n"
        )

    max_obj_id = max(objs_map.keys())
    buf = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
    offsets: list[int] = [0] * (max_obj_id + 1)
    for oid in range(1, max_obj_id + 1):
        offsets[oid] = len(buf)
        buf.extend(objs_map[oid])

    xref_start = len(buf)
    buf.extend(f"xref\n0 {max_obj_id + 1}\n".encode("ascii"))
    buf.extend(b"0000000000 65535 f \n")
    for oid in range(1, max_obj_id + 1):
        buf.extend(f"{offsets[oid]:010d} 00000 n \n".encode("ascii"))

    buf.extend(
        (
            f"trailer\n<< /Size {max_obj_id + 1} /Root 1 0 R >>\n"
            f"startxref\n{xref_start}\n%%EOF\n"
        ).encode("ascii")
    )
    return bytes(buf)



def compute_page_count(
    record: SequenceRecord,
    options: SequenceGraphicOptions | None = None,
    page: PageSetup | None = None,
) -> int:
    """Return the number of pages required for the given layout and page setup."""
    opts = options or SequenceGraphicOptions()
    pg = page or PageSetup()
    scene = _build_sequence_scene(record, opts)
    return len(_compute_page_bands_scene_units(scene, pg))


def render_annotated_sequence_svg_pages(
    record: SequenceRecord,
    options: SequenceGraphicOptions | None = None,
    page: PageSetup | None = None,
) -> list[str]:
    """Render one standalone page-sized SVG string per page."""
    opts = options or SequenceGraphicOptions()
    pg = page or PageSetup()
    scene = _build_sequence_scene(record, opts)
    pw, ph = pg.page_size_pt()
    m = max(0.0, float(pg.margin_pt))
    box_w, box_h = pg.sequence_box_pt()
    bands = _compute_page_bands_scene_units(scene, pg)
    num_pages = len(bands)

    pages_svg: list[str] = []
    for p_idx, (y_slice_start, band_h, sc) in enumerate(bands):
        y_slice_end = y_slice_start + band_h
        clip_id = f"page_clip_{p_idx}"

        lines = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{pw:.2f}pt" height="{ph:.2f}pt" viewBox="0 0 {pw:.2f} {ph:.2f}">',
            f'  <defs><clipPath id="{clip_id}"><rect x="0" y="0" width="{box_w:.2f}" height="{box_h:.2f}"/></clipPath></defs>',
            f'  <rect x="0" y="0" width="{pw:.2f}" height="{ph:.2f}" fill="#ffffff"/>',
            f'  <g transform="translate({m:.2f},{m:.2f})" clip-path="url(#{clip_id})">',
            f'    <g transform="translate(0,{-y_slice_start * sc:.5f}) scale({sc:.5f})">',
        ]

        for x, y, w, h, fill, stroke, sw in scene.rects:
            if (y + h) < y_slice_start - 2.0 or y > y_slice_end + 2.0:
                continue
            lines.append(
                f'      <rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
                f'fill="{xml_escape(fill)}" stroke="{xml_escape(stroke)}" stroke-width="{sw:.2f}"/>'
            )
        for pts, fill, stroke, sw in scene.polygons:
            ys = [py for _px, py in pts]
            if max(ys) < y_slice_start - 2.0 or min(ys) > y_slice_end + 2.0:
                continue
            pts_str = " ".join(f"{px:.2f},{py:.2f}" for px, py in pts)
            lines.append(
                f'      <polygon points="{pts_str}" fill="{xml_escape(fill)}" '
                f'stroke="{xml_escape(stroke)}" stroke-width="{sw:.2f}"/>'
            )
        for x0, y0, x1, y1, stroke, sw, dashed in scene.lines:
            if max(y0, y1) < y_slice_start - 2.0 or min(y0, y1) > y_slice_end + 2.0:
                continue
            dash_attr = ' stroke-dasharray="3,2"' if dashed else ""
            lines.append(
                f'      <line x1="{x0:.2f}" y1="{y0:.2f}" x2="{x1:.2f}" y2="{y1:.2f}" '
                f'stroke="{xml_escape(stroke)}" stroke-width="{sw:.2f}"{dash_attr}/>'
            )
        for x, y, txt, fsz, color, anchor, bold in scene.texts:
            if y < y_slice_start - 4.0 or y > y_slice_end + 4.0:
                continue
            fw = ' font-weight="bold"' if bold else ""
            lines.append(
                f'      <text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" '
                f'font-family="Courier New, monospace" font-size="{fsz:.2f}"{fw} '
                f'fill="{xml_escape(color)}">{xml_escape(txt)}</text>'
            )

        lines.append("    </g>")
        lines.append("  </g>")
        if num_pages > 1:
            lines.append(
                f'  <text x="{pw - m:.2f}" y="{ph - max(10.0, m * 0.45):.2f}" text-anchor="end" '
                f'font-family="Courier New, monospace" font-size="8.00" fill="#607d8b">Page {p_idx + 1} of {num_pages}</text>'
            )
        lines.append("</svg>")
        pages_svg.append("\n".join(lines) + "\n")
    return pages_svg


def _encode_rgb_png_bytes(width: int, height: int, rgb_rows: bytearray) -> bytes:
    def chunk(tag: bytes, data: bytes) -> bytes:
        crc = zlib.crc32(tag + data) & 0xFFFFFFFF
        return len(data).to_bytes(4, "big") + tag + data + crc.to_bytes(4, "big")

    raw = bytearray()
    stride = width * 3
    for y in range(height):
        raw.append(0)
        raw.extend(rgb_rows[y * stride : (y + 1) * stride])

    ihdr = width.to_bytes(4, "big") + height.to_bytes(4, "big") + bytes([8, 2, 0, 0, 0])
    return (
        b"\x89PNG\r\n\x1a\n"
        + chunk(b"IHDR", ihdr)
        + chunk(b"IDAT", zlib.compress(bytes(raw), level=6))
        + chunk(b"IEND", b"")
    )


def render_annotated_sequence_png_bytes(
    record: SequenceRecord,
    options: SequenceGraphicOptions | None = None,
    page: PageSetup | None = None,
) -> bytes:
    """Render annotated sequence graphic to PNG bytes (1 page or stacked pages when multi-page)."""
    opts = options or SequenceGraphicOptions()
    pg = page or PageSetup()
    scene = _build_sequence_scene(record, opts)
    pw_pt, ph_pt, ox_pt, oy_pt, fit_scale = _compute_page_transform(scene, pg)
    box_w_pt, box_h_pt = pg.sequence_box_pt()

    dpi = max(36, min(600, int(pg.dpi)))
    px_per_pt = dpi / 72.0
    img_w = max(64, int(round(pw_pt * px_per_pt)))
    single_h = max(64, int(round(ph_pt * px_per_pt)))

    bands = _compute_page_bands_scene_units(scene, pg)
    num_p = len(bands)
    slices = [(y_s, i * ph_pt, sc) for i, (y_s, _bh, sc) in enumerate(bands)]
    img_h = single_h * num_p

    ox_px = ox_pt * px_per_pt
    oy_px = oy_pt * px_per_pt

    if importlib.util.find_spec("PIL") is not None:
        from PIL import Image, ImageDraw, ImageFont

        img = Image.new("RGB", (img_w, img_h), (255, 255, 255))
        draw = ImageDraw.Draw(img)

        font_cache: dict[int, ImageFont.ImageFont] = {}
        for y_scene_off, page_y_pt, sc in slices:
            total_scale = sc * px_per_pt
            page_top_px = page_y_pt * px_per_pt
            for x, y, w, h, fill, stroke, _sw in scene.rects:
                if (y + h) < y_scene_off - 4.0 or y > y_scene_off + box_h_pt + 4.0:
                    continue
                x0 = ox_px + x * total_scale
                y0 = page_top_px + oy_px + (y - y_scene_off) * total_scale
                draw.rectangle(
                    [x0, y0, x0 + w * total_scale, y0 + h * total_scale],
                    fill=_hex_to_rgb_int(fill),
                    outline=_hex_to_rgb_int(stroke),
                )
            for pts, fill, stroke, _sw in scene.polygons:
                ys = [py for _px, py in pts]
                if max(ys) < y_scene_off - 4.0 or min(ys) > y_scene_off + box_h_pt + 4.0:
                    continue
                t_pts = [
                    (ox_px + px * total_scale, page_top_px + oy_px + (py - y_scene_off) * total_scale)
                    for px, py in pts
                ]
                if len(t_pts) >= 3:
                    draw.polygon(t_pts, fill=_hex_to_rgb_int(fill), outline=_hex_to_rgb_int(stroke))
            for x0, y0, x1, y1, stroke, sw, _dashed in scene.lines:
                if max(y0, y1) < y_scene_off - 4.0 or min(y0, y1) > y_scene_off + box_h_pt + 4.0:
                    continue
                draw.line(
                    [
                        (ox_px + x0 * total_scale, page_top_px + oy_px + (y0 - y_scene_off) * total_scale),
                        (ox_px + x1 * total_scale, page_top_px + oy_px + (y1 - y_scene_off) * total_scale),
                    ],
                    fill=_hex_to_rgb_int(stroke),
                    width=max(1, int(round(sw * total_scale))),
                )
            for x, y, txt, fsz, color, anchor, _bold in scene.texts:
                if y < y_scene_off - 8.0 or y > y_scene_off + box_h_pt + 12.0:
                    continue
                px_sz = max(7, int(round(fsz * total_scale)))
                if px_sz not in font_cache:
                    try:
                        font_cache[px_sz] = ImageFont.truetype("DejaVuSansMono-Bold.ttf", px_sz)
                    except Exception:
                        font_cache[px_sz] = ImageFont.load_default()
                fnt = font_cache[px_sz]
                tx = ox_px + x * total_scale
                ty = page_top_px + oy_px + ((y - y_scene_off) - fsz * 0.75) * total_scale
                bbox = draw.textbbox((0, 0), txt, font=fnt)
                tw = bbox[2] - bbox[0]
                if anchor == "middle":
                    tx -= tw / 2.0
                elif anchor == "end":
                    tx -= tw
                draw.text((tx, ty), txt, fill=_hex_to_rgb_int(color), font=fnt)

        bio = io.BytesIO()
        img.save(bio, format="PNG", dpi=(dpi, dpi))
        return bio.getvalue()

    buf = bytearray([255] * (img_w * img_h * 3))
    for y_scene_off, page_y_pt, sc in slices:
        total_scale = sc * px_per_pt
        page_top_px = page_y_pt * px_per_pt
        for x, y, w, h, fill, _stroke, _sw in scene.rects:
            if (y + h) < y_scene_off - 4.0 or y > y_scene_off + box_h_pt + 4.0:
                continue
            r, g, b = _hex_to_rgb_int(fill)
            x0 = max(0, int(ox_px + x * total_scale))
            y0 = max(0, int(page_top_px + oy_px + (y - y_scene_off) * total_scale))
            x1 = min(img_w, int(ox_px + (x + w) * total_scale))
            y1 = min(img_h, int(page_top_px + oy_px + (y + h - y_scene_off) * total_scale))
            for yy in range(y0, y1):
                row_off = yy * img_w * 3
                for xx in range(x0, x1):
                    p = row_off + xx * 3
                    buf[p] = r
                    buf[p + 1] = g
                    buf[p + 2] = b
    return _encode_rgb_png_bytes(img_w, img_h, buf)


def export_annotated_sequence_graphic(
    filepath: str | Path,
    record: SequenceRecord,
    options: SequenceGraphicOptions | None = None,
    page: PageSetup | None = None,
) -> Path:
    out = Path(filepath)
    ext = out.suffix.lower()
    if ext == ".pdf":
        out.write_bytes(render_annotated_sequence_pdf_bytes(record, options=options, page=page))
    elif ext == ".png":
        out.write_bytes(render_annotated_sequence_png_bytes(record, options=options, page=page))
    else:
        out.write_text(
            render_annotated_sequence_svg(record, options=options, page=page),
            encoding="utf-8",
        )
    return out
