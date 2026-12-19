#!/usr/bin/env python3
"""Build Chrome/Edge (.zip) and Firefox (.xpi) packages from browser-extension/."""

from __future__ import annotations

import argparse
import copy
import json
import zipfile
from pathlib import Path

GECKO_ADDON_ID = "connector@pybioedit.org"
GECKO_MIN_VERSION = "142.0"

_IGNORED_NAMES = {".DS_Store", "Thumbs.db", "__pycache__"}


def build_firefox_manifest(base_manifest: dict) -> dict:
    """Transform the shared Chromium MV3 manifest into a desktop Firefox 142+ MV3 manifest."""
    ff = copy.deepcopy(base_manifest)
    bg = ff.get("background")
    if isinstance(bg, dict) and "service_worker" in bg:
        sw = bg["service_worker"]
        ff["background"] = {"scripts": [sw]}
    ff["browser_specific_settings"] = {
        "gecko": {
            "id": GECKO_ADDON_ID,
            "strict_min_version": GECKO_MIN_VERSION,
            "data_collection_permissions": {
                "required": ["none"],
            },
        }
    }
    return ff


def _iter_extension_files(ext_dir: Path) -> list[Path]:
    files: list[Path] = []
    for p in sorted(ext_dir.rglob("*")):
        if not p.is_file():
            continue
        if any(part in _IGNORED_NAMES or part.startswith(".") for part in p.relative_to(ext_dir).parts):
            continue
        files.append(p)
    return files


def package_extension(
    ext_dir: Path,
    out_dir: Path,
    target: str = "all",
) -> list[Path]:
    """Package `ext_dir` into Chrome (.zip) and/or Firefox (.xpi) archives under `out_dir`."""
    manifest_path = ext_dir / "manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"manifest.json not found under {ext_dir}")

    base_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    version = str(base_manifest.get("version") or "0.0.0").strip()
    out_dir.mkdir(parents=True, exist_ok=True)
    files = _iter_extension_files(ext_dir)
    written: list[Path] = []

    if target in ("all", "chrome"):
        chrome_zip = out_dir / f"pybioedit-connector-{version}-chrome.zip"
        with zipfile.ZipFile(chrome_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for p in files:
                zf.write(p, arcname=p.relative_to(ext_dir).as_posix())
        written.append(chrome_zip)

    if target in ("all", "firefox"):
        ff_manifest = build_firefox_manifest(base_manifest)
        firefox_xpi = out_dir / f"pybioedit-connector-{version}-firefox.xpi"
        with zipfile.ZipFile(firefox_xpi, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for p in files:
                rel = p.relative_to(ext_dir).as_posix()
                if rel == "manifest.json":
                    zf.writestr("manifest.json", json.dumps(ff_manifest, indent=2) + "\n")
                else:
                    zf.write(p, arcname=rel)
        written.append(firefox_xpi)

    return written


def main() -> int:
    repo_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description="Package PyBioEdit browser extension for Chrome/Edge and Firefox.")
    parser.add_argument(
        "--ext-dir",
        type=Path,
        default=repo_root / "browser-extension",
        help="Path to browser-extension source directory.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=repo_root / "dist",
        help="Output directory for .zip and .xpi archives.",
    )
    parser.add_argument(
        "--target",
        choices=("all", "chrome", "firefox"),
        default="all",
        help="Which browser package(s) to build.",
    )
    args = parser.parse_args()
    artifacts = package_extension(args.ext_dir, args.out_dir, target=args.target)
    for art in artifacts:
        print(f"Built {art} ({art.stat().st_size:,} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
