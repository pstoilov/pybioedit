#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "Usage: $0 <path-to-update.patch|.diff|.zip>" >&2
  exit 1
fi

UPDATE_PATH="$1"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$REPO_ROOT"

if [[ ! -f "$UPDATE_PATH" ]]; then
  echo "Error: Update file not found: $UPDATE_PATH" >&2
  exit 1
fi

EXT="${UPDATE_PATH##*.}"
EXT_LOWER="$(printf '%s' "$EXT" | tr '[:upper:]' '[:lower:]')"

case "$EXT_LOWER" in
  patch|diff)
    echo "Checking and applying patch: $UPDATE_PATH"
    git apply --check "$UPDATE_PATH"
    git apply "$UPDATE_PATH"
    ;;
  zip)
    echo "Extracting zip archive: $UPDATE_PATH"
    TMP_DIR="$(mktemp -d "${TMPDIR:-/tmp}/pybioedit_update_XXXXXX")"
    trap 'rm -rf "$TMP_DIR"' EXIT
    if command -v unzip >/dev/null 2>&1; then
      unzip -q -o "$UPDATE_PATH" -d "$TMP_DIR"
    else
      python3 -m zipfile -e "$UPDATE_PATH" "$TMP_DIR"
    fi
    cp -r "$TMP_DIR"/. "$REPO_ROOT"/
    ;;
  *)
    echo "Error: Unsupported update format '.$EXT'. Expected .patch, .diff, or .zip." >&2
    exit 1
    ;;
esac

echo "Running unittest suite..."
export PYTHONPATH="$REPO_ROOT/src${PYTHONPATH:+:$PYTHONPATH}"
python3 -m unittest discover -s "$REPO_ROOT/tests" -v

echo ""
echo "Current git status:"
git status -s