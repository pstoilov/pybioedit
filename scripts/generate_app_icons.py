#!/usr/bin/env python3
"""Generate multi-platform PyBioEdit desktop & browser extension icons from master PNGs.

Requires Pillow (`pip install pillow`).

Usage:
    python scripts/generate_app_icons.py
    python scripts/generate_app_icons.py --msix
"""

from __future__ import annotations

import argparse
from pathlib import Path

from PIL import Image

ICO_SIZES: list[tuple[int, int]] = [
    (16, 16),
    (24, 24),
    (32, 32),
    (48, 48),
    (64, 64),
    (128, 128),
    (256, 256),
]

EXT_SIZES: tuple[int, ...] = (16, 32, 48, 128)


def _save_resized(img: Image.Image, out_path: Path, size: tuple[int, int]) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    resized = img.resize(size, Image.Resampling.LANCZOS)
    resized.save(out_path, format="PNG", optimize=True)


def _save_wide_tile(img: Image.Image, out_path: Path, width: int = 310, height: int = 150) -> None:
    """Create a centered transparent wide tile (e.g. MSIX Wide310x150Logo.png)."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    canvas = Image.new("RGBA", (width, height), (0, 0, 0, 0))
    icon_h = int(round(height * 0.84))
    resized = img.resize((icon_h, icon_h), Image.Resampling.LANCZOS)
    x = (width - icon_h) // 2
    y = (height - icon_h) // 2
    canvas.paste(resized, (x, y), resized)
    canvas.save(out_path, format="PNG", optimize=True)


def generate_icons(
    repo_root: Path,
    app_master_path: Path | None = None,
    ext_master_path: Path | None = None,
    include_msix: bool = False,
) -> list[Path]:
    """Generate desktop (.png, .ico, .icns) and browser extension PNG icons."""
    icons_dir = repo_root / "packaging" / "icons"
    app_src = app_master_path or (icons_dir / "pybioedit_app_master.png")
    ext_src = ext_master_path or (icons_dir / "pybioedit_ext_master.png")

    if not app_src.is_file():
        raise FileNotFoundError(f"App master icon not found: {app_src}")
    if not ext_src.is_file():
        raise FileNotFoundError(f"Extension master icon not found: {ext_src}")

    app_img = Image.open(app_src).convert("RGBA")
    ext_img = Image.open(ext_src).convert("RGBA")
    written: list[Path] = []

    # 1. Runtime Qt PNG icon (256x256)
    runtime_png = repo_root / "src" / "pybioedit" / "assets" / "pybioedit.png"
    _save_resized(app_img, runtime_png, (256, 256))
    written.append(runtime_png)

    # 2. Windows multi-size .ico
    win_ico = icons_dir / "pybioedit.ico"
    win_ico.parent.mkdir(parents=True, exist_ok=True)
    app_img.save(win_ico, format="ICO", sizes=ICO_SIZES)
    written.append(win_ico)

    # 3. macOS .icns
    mac_icns = icons_dir / "pybioedit.icns"
    app_img.save(mac_icns, format="ICNS")
    written.append(mac_icns)

    # 4. Browser extension PNGs (Chrome, Edge, Firefox)
    ext_out_dir = repo_root / "browser-extension" / "icons"
    for sz in EXT_SIZES:
        out_p = ext_out_dir / f"icon{sz}.png"
        _save_resized(ext_img, out_p, (sz, sz))
        written.append(out_p)

    # 5. Optional Windows Store MSIX visual assets
    if include_msix:
        msix_dir = repo_root / "packaging" / "windows" / "Assets"
        for name, sz in (
            ("StoreLogo.png", (50, 50)),
            ("Square44x44Logo.png", (44, 44)),
            ("Square150x150Logo.png", (150, 150)),
        ):
            out_p = msix_dir / name
            _save_resized(app_img, out_p, sz)
            written.append(out_p)
        wide_p = msix_dir / "Wide310x150Logo.png"
        _save_wide_tile(app_img, wide_p, 310, 150)
        written.append(wide_p)

    return written


def main() -> int:
    repo_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(
        description="Generate PyBioEdit multi-platform desktop & browser extension icons."
    )
    parser.add_argument("--app-master", type=Path, default=None, help="Path to 1024x1024 app master PNG.")
    parser.add_argument("--ext-master", type=Path, default=None, help="Path to 1024x1024 extension master PNG.")
    parser.add_argument("--msix", action="store_true", help="Also generate Windows Store MSIX tile PNGs.")
    args = parser.parse_args()

    outputs = generate_icons(
        repo_root=repo_root,
        app_master_path=args.app_master,
        ext_master_path=args.ext_master,
        include_msix=args.msix,
    )
    for p in outputs:
        print(f"Generated {p.relative_to(repo_root)} ({p.stat().st_size:,} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
