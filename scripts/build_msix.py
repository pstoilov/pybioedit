#!/usr/bin/env python3
"""Stage and package the PyInstaller Windows --onedir build into a Microsoft Store MSIX."""

from __future__ import annotations

import argparse
import glob
import os
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TEMPLATE = REPO_ROOT / "packaging" / "msix" / "AppxManifest.xml.template"
DEFAULT_PYPROJECT = REPO_ROOT / "pyproject.toml"

STORE_ASSET_SPECS: tuple[tuple[str, int, int], ...] = (
    ("StoreLogo.png", 50, 50),
    ("Square44x44Logo.png", 44, 44),
    ("Square150x150Logo.png", 150, 150),
    ("Wide310x150Logo.png", 310, 150),
)

ICON_CANDIDATES: tuple[Path, ...] = (
    REPO_ROOT / "src" / "pybioedit" / "ui_qt" / "assets" / "app_icon_256.png",
    REPO_ROOT / "src" / "pybioedit" / "ui_qt" / "assets" / "pybioedit_256.png",
    REPO_ROOT / "browser-extension" / "icons" / "icon128.png",
)


def read_project_version(pyproject_path: Path = DEFAULT_PYPROJECT) -> str:
    """Read `version = "X.Y.Z"` from pyproject.toml using stdlib only."""
    text = pyproject_path.read_text(encoding="utf-8")
    m = re.search(r'(?m)^version\s*=\s*"([^"]+)"', text)
    if not m:
        raise ValueError(f"Could not find version in {pyproject_path}")
    return m.group(1).strip()


def to_msix_version(version: str) -> str:
    """Convert a 3-part SemVer (X.Y.Z) or 4-part version into MSIX Major.Minor.Build.Revision."""
    clean = version.strip().lstrip("vV").split("-", 1)[0].split("+", 1)[0]
    parts = clean.split(".")
    if len(parts) == 3:
        parts.append("0")
    if len(parts) != 4 or not all(p.isdigit() for p in parts):
        raise ValueError(f"Invalid MSIX version string: {version!r}")
    return ".".join(str(int(p)) for p in parts)


def render_manifest(
    template_path: Path,
    *,
    identity_name: str,
    publisher: str,
    publisher_display_name: str,
    version: str,
) -> str:
    """Substitute Partner Center identity placeholders and validate resulting XML."""
    msix_ver = to_msix_version(version)
    raw = template_path.read_text(encoding="utf-8")
    rendered = (
        raw.replace("${MSIX_IDENTITY_NAME}", identity_name)
        .replace("${MSIX_PUBLISHER}", publisher)
        .replace("${MSIX_PUBLISHER_DISPLAY_NAME}", publisher_display_name)
        .replace("${MSIX_VERSION}", msix_ver)
    )
    ET.fromstring(rendered)
    return rendered


def find_source_icon(explicit_icon: Path | None = None) -> Path:
    if explicit_icon is not None:
        if not explicit_icon.is_file():
            raise FileNotFoundError(f"Icon file not found: {explicit_icon}")
        return explicit_icon
    for cand in ICON_CANDIDATES:
        if cand.is_file():
            return cand
    raise FileNotFoundError("No source PNG icon found for MSIX tile assets.")


def generate_store_assets(source_icon: Path, assets_dir: Path) -> list[Path]:
    """Generate required Store tile PNGs (using Pillow when available, else copying source PNG)."""
    assets_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    try:
        from PIL import Image  # type: ignore
    except ImportError:
        Image = None

    for filename, width, height in STORE_ASSET_SPECS:
        dest = assets_dir / filename
        if Image is not None:
            with Image.open(source_icon).convert("RGBA") as src_img:
                canvas = Image.new("RGBA", (width, height), (0, 0, 0, 0))
                pad = max(2, int(min(width, height) * 0.12))
                fit = max(1, min(width, height) - 2 * pad)
                resized = src_img.resize((fit, fit), Image.Resampling.LANCZOS)
                canvas.paste(resized, ((width - fit) // 2, (height - fit) // 2), resized)
                canvas.save(dest, format="PNG")
        else:
            shutil.copy2(source_icon, dest)
        written.append(dest)
    return written


def stage_msix_layout(
    bundle_dir: Path,
    staging_dir: Path,
    *,
    template_path: Path = DEFAULT_TEMPLATE,
    identity_name: str,
    publisher: str,
    publisher_display_name: str,
    version: str,
    source_icon: Path | None = None,
) -> Path:
    """Copy PyInstaller --onedir output, AppxManifest.xml, and Assets/ into staging_dir."""
    if not bundle_dir.is_dir():
        raise FileNotFoundError(f"PyInstaller bundle directory not found: {bundle_dir}")
    if staging_dir.exists():
        shutil.rmtree(staging_dir)
    shutil.copytree(bundle_dir, staging_dir)

    manifest_xml = render_manifest(
        template_path,
        identity_name=identity_name,
        publisher=publisher,
        publisher_display_name=publisher_display_name,
        version=version,
    )
    (staging_dir / "AppxManifest.xml").write_text(manifest_xml, encoding="utf-8", newline="\n")

    icon_path = find_source_icon(source_icon)
    generate_store_assets(icon_path, staging_dir / "Assets")
    return staging_dir


def find_makeappx() -> Path:
    """Locate Windows SDK makeappx.exe."""
    in_path = shutil.which("makeappx.exe") or shutil.which("makeappx")
    if in_path:
        return Path(in_path)
    kits = sorted(glob.glob(r"C:\Program Files (x86)\Windows Kits\10\bin\*\x64\makeappx.exe"))
    if kits:
        return Path(kits[-1])
    raise FileNotFoundError("makeappx.exe not found. Install the Windows 10/11 SDK.")


def pack_msix(staging_dir: Path, out_msix: Path) -> Path:
    """Invoke makeappx.exe pack to produce the final .msix package."""
    out_msix.parent.mkdir(parents=True, exist_ok=True)
    makeappx = find_makeappx()
    cmd = [str(makeappx), "pack", "/d", str(staging_dir), "/p", str(out_msix), "/o"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"makeappx pack failed:\n{proc.stdout}\n{proc.stderr}")
    return out_msix


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Stage and build a Microsoft Store MSIX for PyBioEdit.")
    parser.add_argument("--bundle-dir", type=Path, default=REPO_ROOT / "dist" / "PyBioEdit")
    parser.add_argument("--staging-dir", type=Path, default=REPO_ROOT / "dist" / "msix-staging")
    parser.add_argument("--out-msix", type=Path, default=None)
    parser.add_argument("--template", type=Path, default=DEFAULT_TEMPLATE)
    parser.add_argument("--icon", type=Path, default=None)
    parser.add_argument("--version", default=None, help="Override version (defaults to pyproject.toml)")
    parser.add_argument("--identity-name", default=os.environ.get("MSIX_IDENTITY_NAME", ""))
    parser.add_argument("--publisher", default=os.environ.get("MSIX_PUBLISHER", ""))
    parser.add_argument(
        "--publisher-display-name",
        default=os.environ.get("MSIX_PUBLISHER_DISPLAY_NAME", "PyBioEdit"),
    )
    parser.add_argument(
        "--allow-placeholder",
        action="store_true",
        help="Use placeholder Partner Center identity values for local dry-run testing.",
    )
    parser.add_argument("--stage-only", action="store_true", help="Stage files without invoking makeappx.exe.")
    args = parser.parse_args(argv)

    version = args.version or read_project_version()
    identity_name = args.identity_name.strip()
    publisher = args.publisher.strip()
    if not identity_name or not publisher:
        if args.allow_placeholder:
            identity_name = identity_name or "PyBioEdit.DevPlaceholder"
            publisher = publisher or "CN=00000000-0000-0000-0000-000000000000"
        else:
            parser.error(
                "MSIX_IDENTITY_NAME and MSIX_PUBLISHER are required (set env vars, pass flags, or use --allow-placeholder)."
            )

    stage_msix_layout(
        args.bundle_dir,
        args.staging_dir,
        template_path=args.template,
        identity_name=identity_name,
        publisher=publisher,
        publisher_display_name=args.publisher_display_name.strip() or "PyBioEdit",
        version=version,
        source_icon=args.icon,
    )
    print(f"Staged MSIX layout in: {args.staging_dir}")

    if args.stage_only:
        return 0

    out_msix = args.out_msix or (REPO_ROOT / "dist" / f"PyBioEdit-{version}-x64.msix")
    pack_msix(args.staging_dir, out_msix)
    print(f"Built MSIX package: {out_msix}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
