#!/usr/bin/env bash
# Commit a bug fix on main, cherry-pick it onto release/v1.0,
# and optionally tag a patch release on release/v1.0.
#
# Intended location: scripts/release_fix.sh
# Usage:
#   ./scripts/release_fix.sh -m "Fix Primer3 Windows bundle" [-t v1.0.2] [-a] [--skip-tests]

set -euo pipefail

MAIN_BRANCH="main"
RELEASE_BRANCH="release/v1.0"
COMMIT_MSG=""
RELEASE_TAG=""
STAGE_ALL=false
SKIP_TESTS=false
WORKFLOW_FILE=".github/workflows/build.yml"

usage() {
    cat <<'EOF'
Usage: ./scripts/release_fix.sh -m "<commit message>" [options]

Options:
  -m, --message <msg>         Commit message (required)
  -t, --tag <tag>             Optional annotated patch tag to create & push on release branch (e.g. v1.0.2)
  -a, --all                   Stage all modified and untracked files (git add -A)
      --main-branch <br>      Main branch name (default: main)
      --release-branch <br>   Release branch name (default: release/v1.0)
      --skip-tests            Skip running tests before committing
  -h, --help                  Show this help message
EOF
}

find_python() {
    if [[ -x ".venv/bin/python" ]]; then
        echo ".venv/bin/python"
    elif [[ -x "venv/bin/python" ]]; then
        echo "venv/bin/python"
    elif command -v python3 >/dev/null 2>&1; then
        echo "python3"
    elif command -v python >/dev/null 2>&1; then
        echo "python"
    else
        return 1
    fi
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -m|--message)
            COMMIT_MSG="${2:-}"
            shift 2
            ;;
        -t|--tag)
            RELEASE_TAG="${2:-}"
            shift 2
            ;;
        -a|--all)
            STAGE_ALL=true
            shift
            ;;
        --main-branch)
            MAIN_BRANCH="${2:-}"
            shift 2
            ;;
        --release-branch)
            RELEASE_BRANCH="${2:-}"
            shift 2
            ;;
        --skip-tests)
            SKIP_TESTS=true
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "Error: Unknown argument: $1" >&2
            usage >&2
            exit 1
            ;;
    esac
done

if [[ -z "$COMMIT_MSG" ]]; then
    echo "Error: Commit message (-m / --message) is required." >&2
    usage >&2
    exit 1
fi

if ! git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    echo "Error: Must be run inside a Git repository." >&2
    exit 1
fi

CURRENT_BRANCH="$(git branch --show-current)"
if [[ "$CURRENT_BRANCH" != "$MAIN_BRANCH" ]]; then
    echo "Error: Currently on '$CURRENT_BRANCH'. Switch to '$MAIN_BRANCH' first:" >&2
    echo "  git checkout $MAIN_BRANCH" >&2
    exit 1
fi

if [[ -n "$RELEASE_TAG" ]]; then
    if [[ "$RELEASE_TAG" != v* ]]; then
        echo "Error: Tag '$RELEASE_TAG' should start with 'v' (e.g. v1.0.2) to trigger GitHub Releases." >&2
        exit 1
    fi
    if git rev-parse -q --verify "refs/tags/$RELEASE_TAG" >/dev/null; then
        echo "Error: Tag '$RELEASE_TAG' already exists locally." >&2
        exit 1
    fi
fi

if [[ "$STAGE_ALL" == true ]]; then
    git add -A
fi

if git diff --cached --quiet; then
    echo "Error: No staged changes to commit." >&2
    echo "Stage files with 'git add <files>' or re-run with '-a' (--all)." >&2
    git status --short >&2
    exit 1
fi

# Validate GitHub Actions workflow YAML before committing
if [[ -f "$WORKFLOW_FILE" ]]; then
    if PYTHON_BIN="$(find_python)"; then
        echo "==> Checking YAML syntax ($WORKFLOW_FILE)..."
        "$PYTHON_BIN" -c '
import sys
try:
    import yaml
except ImportError:
    print("Warning: PyYAML not installed; skipping YAML syntax check.", file=sys.stderr)
    sys.exit(0)
with open(sys.argv[1], encoding="utf-8") as fh:
    yaml.safe_load(fh)
print(f"YAML syntax OK: {sys.argv[1]}")
' "$WORKFLOW_FILE"
    else
        echo "Warning: Python not found; skipping YAML syntax check." >&2
    fi
fi

if [[ "$SKIP_TESTS" == false ]]; then
    echo "==> Running test suite..."
    if command -v pytest >/dev/null 2>&1; then
        pytest -v
    elif PYTHON_BIN="$(find_python)"; then
        PYTHONPATH="src${PYTHONPATH:+:$PYTHONPATH}" "$PYTHON_BIN" -m unittest discover -s tests -v
    else
        echo "Error: Could not find pytest or Python. Activate your virtual environment or re-run with --skip-tests." >&2
        exit 1
    fi
fi

echo "==> Committing fix on $MAIN_BRANCH..."
git commit -m "$COMMIT_MSG"
COMMIT_HASH="$(git rev-parse --short HEAD)"
echo "Created commit $COMMIT_HASH on $MAIN_BRANCH."

echo "==> Pushing $MAIN_BRANCH to origin..."
git push origin "$MAIN_BRANCH"

echo "==> Cherry-picking $COMMIT_HASH onto $RELEASE_BRANCH..."
git checkout "$RELEASE_BRANCH"
git pull --ff-only origin "$RELEASE_BRANCH"

if ! git cherry-pick "$COMMIT_HASH"; then
    cat >&2 <<EOF

Cherry-pick conflict on $RELEASE_BRANCH while applying $COMMIT_HASH.
Resolve the conflicts, then run:
  git cherry-pick --continue
  git push origin $RELEASE_BRANCH
EOF
    if [[ -n "$RELEASE_TAG" ]]; then
        cat >&2 <<EOF
  git tag -a "$RELEASE_TAG" -m "PyBioEdit $RELEASE_TAG - $COMMIT_MSG"
  git push origin "$RELEASE_TAG"
EOF
    fi
    cat >&2 <<EOF
  git checkout $MAIN_BRANCH
EOF
    exit 1
fi

echo "==> Pushing $RELEASE_BRANCH to origin..."
git push origin "$RELEASE_BRANCH"

if [[ -n "$RELEASE_TAG" ]]; then
    echo "==> Tagging $RELEASE_TAG on $RELEASE_BRANCH and pushing tag..."
    git tag -a "$RELEASE_TAG" -m "PyBioEdit $RELEASE_TAG - $COMMIT_MSG"
    git push origin "$RELEASE_TAG"
fi

echo "==> Returning to $MAIN_BRANCH..."
git checkout "$MAIN_BRANCH"

echo ""
echo "Done!"
echo "  Commit:  $COMMIT_HASH ($COMMIT_MSG)"
echo "  Updated: $MAIN_BRANCH, $RELEASE_BRANCH"
if [[ -n "$RELEASE_TAG" ]]; then
    echo "  Tagged:  $RELEASE_TAG on $RELEASE_BRANCH (GitHub Actions release workflow triggered)"
fi
