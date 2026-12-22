#!/usr/bin/env bash
# Install (or uninstall) Linux XDG desktop entry and MIME file associations for PyBioEdit.
set -euo pipefail

XDG_DATA_HOME="${XDG_DATA_HOME:-$HOME/.local/share}"
APP_DIR="$XDG_DATA_HOME/applications"
MIME_DIR="$XDG_DATA_HOME/mime/packages"
ICON_DIR="$XDG_DATA_HOME/icons/hicolor/256x256/apps"

DESKTOP_FILE="$APP_DIR/pybioedit.desktop"
MIME_FILE="$MIME_DIR/pybioedit.xml"
ICON_FILE="$ICON_DIR/pybioedit.png"

if [[ "${1:-}" == "--uninstall" ]]; then
  rm -f "$DESKTOP_FILE" "$MIME_FILE" "$ICON_FILE"
  command -v update-mime-database >/dev/null 2>&1 && update-mime-database "$XDG_DATA_HOME/mime" || true
  command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$APP_DIR" || true
  echo "Removed PyBioEdit Linux desktop entry and MIME associations."
  exit 0
fi

EXEC_PATH="${1:-}"
if [[ -z "$EXEC_PATH" ]]; then
  if command -v pybioedit >/dev/null 2>&1; then
    EXEC_PATH="$(command -v pybioedit)"
  elif [[ -x "./PyBioEdit-Linux-Ubuntu-x86_64" ]]; then
    EXEC_PATH="$(realpath ./PyBioEdit-Linux-Ubuntu-x86_64)"
  elif [[ -x "./PyBioEdit-Linux-openSUSE-x86_64" ]]; then
    EXEC_PATH="$(realpath ./PyBioEdit-Linux-openSUSE-x86_64)"
  elif [[ -x "./PyBioEdit" ]]; then
    EXEC_PATH="$(realpath ./PyBioEdit)"
  else
    echo "Usage: $0 /path/to/PyBioEdit   (or $0 --uninstall)" >&2
    exit 1
  fi
else
  EXEC_PATH="$(realpath "$EXEC_PATH")"
fi

mkdir -p "$APP_DIR" "$MIME_DIR" "$ICON_DIR"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ICON="$SCRIPT_DIR/../src/pybioedit/assets/pybioedit.png"
if [[ -f "$REPO_ICON" ]]; then
  cp "$REPO_ICON" "$ICON_FILE"
  ICON_VALUE="pybioedit"
else
  ICON_VALUE="applications-science"
fi

cat > "$MIME_FILE" <<'XML'
<?xml version="1.0" encoding="UTF-8"?>
<mime-info xmlns="http://www.freedesktop.org/standards/shared-mime-info">
  <mime-type type="application/x-pybioedit-sequence">
    <comment>Bioinformatics Sequence / Alignment File</comment>
    <sub-class-of type="text/plain"/>
    <glob pattern="*.fasta"/>
    <glob pattern="*.fa"/>
    <glob pattern="*.fas"/>
    <glob pattern="*.fsa"/>
    <glob pattern="*.fna"/>
    <glob pattern="*.faa"/>
    <glob pattern="*.gb"/>
    <glob pattern="*.gbk"/>
    <glob pattern="*.genbank"/>
    <glob pattern="*.embl"/>
    <glob pattern="*.emb"/>
    <glob pattern="*.dna"/>
    <glob pattern="*.fq"/>
    <glob pattern="*.fastq"/>
    <glob pattern="*.aln"/>
    <glob pattern="*.clustal"/>
    <glob pattern="*.phy"/>
    <glob pattern="*.phylip"/>
    <glob pattern="*.sto"/>
    <glob pattern="*.sth"/>
    <glob pattern="*.nex"/>
    <glob pattern="*.nexus"/>
  </mime-type>
  <mime-type type="application/x-pybioedit-trace">
    <comment>Sanger Chromatogram Trace File</comment>
    <glob pattern="*.ab1"/>
    <glob pattern="*.abi"/>
    <glob pattern="*.scf"/>
  </mime-type>
</mime-info>
XML

cat > "$DESKTOP_FILE" <<DESKTOP
[Desktop Entry]
Type=Application
Name=PyBioEdit
Comment=Cross-Platform Sequence Alignment & Sanger Chromatogram Editor
Exec="$EXEC_PATH" %F
Icon=$ICON_VALUE
Terminal=false
Categories=Science;Biology;
MimeType=application/x-pybioedit-sequence;application/x-pybioedit-trace;
StartupWMClass=pybioedit
DESKTOP

command -v update-mime-database >/dev/null 2>&1 && update-mime-database "$XDG_DATA_HOME/mime" || true
command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$APP_DIR" || true

echo "Installed PyBioEdit desktop entry and file associations:"
echo "  Desktop: $DESKTOP_FILE"
echo "  MIME:    $MIME_FILE"
echo "  Exec:    $EXEC_PATH"
