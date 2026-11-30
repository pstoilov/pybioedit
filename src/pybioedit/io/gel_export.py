"""Toolkit-agnostic vector SVG exporter for simulated gel electrophoresis images."""

from __future__ import annotations

from xml.sax.saxutils import escape as xml_escape

from ..models.gel import GelLane, GelSimulationConfig, band_diffusion_scale, simulate_mobility


def render_gel_svg(
    lanes: list[GelLane],
    config: GelSimulationConfig | None = None,
    width: int = 760,
    height: int = 540,
    title: str = "",
) -> str:
    """Render simulated gel lanes into a clean, publication-ready SVG string."""
    cfg = config or GelSimulationConfig()
    n_lanes = max(1, len(lanes))
    dark = bool(cfg.dark_uv_style)

    bg_col = "#121418" if dark else "#ffffff"
    gel_col = "#1b1f26" if dark else "#f7f9fb"
    border_col = "#37474f" if dark else "#b0bec5"
    text_col = "#eceff1" if dark else "#212121"
    sub_col = "#90a4ae" if dark else "#546e7a"
    well_col = "#090a0d" if dark else "#cfd8dc"

    left_pad = 78.0
    right_pad = 24.0
    top_pad = 58.0 if title else 42.0
    bot_pad = 26.0

    # Auto-widen SVG if many lanes are present
    min_lane_w = 88.0
    eff_w = max(float(width), left_pad + right_pad + n_lanes * min_lane_w)
    eff_h = max(320.0, float(height))
    gel_x = left_pad
    gel_y = top_pad
    gel_w = eff_w - left_pad - right_pad
    gel_h = eff_h - top_pad - bot_pad
    lane_w = gel_w / float(n_lanes)

    lines: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{int(round(eff_w))}" height="{int(round(eff_h))}" viewBox="0 0 {eff_w:.1f} {eff_h:.1f}">',
        f'  <rect x="0" y="0" width="{eff_w:.1f}" height="{eff_h:.1f}" fill="{bg_col}"/>',
        f'  <rect x="{gel_x:.1f}" y="{gel_y:.1f}" width="{gel_w:.1f}" height="{gel_h:.1f}" rx="4" fill="{gel_col}" stroke="{border_col}" stroke-width="1.2"/>',
    ]

    if title:
        lines.append(
            f'  <text x="{gel_x:.1f}" y="22.0" font-family="sans-serif" font-size="13" font-weight="bold" fill="{text_col}">{xml_escape(title)}</text>'
        )

    subtitle = f"{cfg.concentration_pct:.1f}% Agarose | {cfg.detection_method.replace('_', ' ').title()}"
    lines.append(
        f'  <text x="{eff_w - right_pad:.1f}" y="{eff_h - 8.0:.1f}" text-anchor="end" font-family="sans-serif" font-size="9" fill="{sub_col}">{xml_escape(subtitle)}</text>'
    )

    well_y = gel_y + 10.0
    well_h = 8.0
    mig_top = well_y + well_h + 10.0
    mig_h = max(40.0, gel_y + gel_h - 14.0 - mig_top)

    for l_idx, lane in enumerate(lanes):
        lx0 = gel_x + l_idx * lane_w
        xc = lx0 + lane_w / 2.0
        bw = min(56.0, lane_w * 0.62)

        # Lane header
        short_name = lane.name if len(lane.name) <= 14 else (lane.name[:13] + "…")
        lines.append(
            f'  <text x="{xc:.1f}" y="{gel_y - 8.0:.1f}" text-anchor="middle" font-family="sans-serif" font-size="10" font-weight="bold" fill="{text_col}">{xml_escape(short_name)}</text>'
        )

        # Loading well
        lines.append(
            f'  <rect x="{xc - bw / 2.0:.1f}" y="{well_y:.1f}" width="{bw:.1f}" height="{well_h:.1f}" rx="1.5" fill="{well_col}" stroke="{border_col}" stroke-width="0.7"/>'
        )

        # Bands
        for band in lane.bands:
            frac = simulate_mobility(
                band.size,
                concentration_pct=cfg.concentration_pct,
                matrix_type=cfg.matrix_type,
            )
            if frac > 1.0:
                continue
            by = mig_top + frac * mig_h
            inten = max(0.12, min(1.0, float(band.intensity)))
            diff_sc = band_diffusion_scale(band.size, matrix_type=cfg.matrix_type)
            bh = (2.6 + 2.4 * inten) * diff_sc
            if dark:
                fill_hex = "#e0f7fa" if lane.is_ladder else "#ffffff"
                opacity = 0.22 + 0.78 * inten
            else:
                fill_hex = "#37474f" if lane.is_ladder else "#111111"
                opacity = 0.20 + 0.80 * inten

            lines.append(
                f'  <rect x="{xc - bw / 2.0:.1f}" y="{by - bh / 2.0:.1f}" width="{bw:.1f}" height="{bh:.1f}" rx="1.2" fill="{fill_hex}" fill-opacity="{opacity:.2f}"/>'
            )

            if lane.is_ladder and l_idx == 0:
                lines.append(
                    f'  <text x="{gel_x - 8.0:.1f}" y="{by + 3.0:.1f}" text-anchor="end" font-family="monospace" font-size="9" fill="{sub_col}">{xml_escape(band.label)}</text>'
                )
            elif cfg.show_band_labels and not lane.is_ladder and band.label:
                lines.append(
                    f'  <text x="{xc + bw / 2.0 + 3.0:.1f}" y="{by + 3.0:.1f}" text-anchor="start" font-family="monospace" font-size="8" fill="{sub_col}">{xml_escape(band.label)}</text>'
                )

    lines.append("</svg>")
    return "\n".join(lines) + "\n"
