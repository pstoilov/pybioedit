#!/usr/bin/env bash
# Commit a bug fix on release/v1.0, optionally tag a patch release,
# and cherry-pick the fix onto main.
#
# Intended location: scripts/release_fix.sh
# Usage:
#   ./scripts/release_fix.sh -m "Fix Primer3 Windows bundle" [-t v1.0.1] [-a] [--skip-tests]

set -euo pipefail

RELEASE_BRANCH="release/v1.0"
MAIN_BRANCH="main"
COMMIT_MSG=""
RELEASE_TAG=""
STAGE_ALL=false
SKIP_TESTS=false

usage() {
    cat <<'EOF'
Usage: ./scripts/release_fix.sh -m "<commit message>" [options]

Options:
  -m, --message <msg>         Commit message (required)
  -t, --tag <tag>             Optional annotated patch tag to create & push (e.g. v1.0.1)
  -a, --all                   Stage all modified and untracked files (git add -A)
      --release-branch <br>   Release branch name (default: release/v1.0)
      --main-branch <br>      Main branch name (default: main)
      --skip-tests            Skip running pytest before committing
  -h, --help                  Show this help message
EOF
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
        --release-branch)
            RELEASE_BRANCH="${2:-}"
            shift 2
            ;;
        --main-branch)
            MAIN_BRANCH="${2:-}"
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
if [[ "$CURRENT_BRANCH" != "$RELEASE_BRANCH" ]]; then
    echo "Error: Currently on '$CURRENT_BRANCH'. Switch to '$RELEASE_BRANCH' first:" >&2
    echo "  git checkout $RELEASE_BRANCH" >&2
    exit 1
fi

if [[ -n "$RELEASE_TAG" ]]; then
    if [[ "$RELEASE_TAG" != v* ]]; then
        echo "Error: Tag '$RELEASE_TAG' should start with 'v' (e.g. v1.0.1) to trigger GitHub Releases." >&2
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

if [[ "$SKIP_TESTS" == false ]]; then
    echo "==> Running test suite (pytest -v)..."
    pytest -v
fi

echo "==> Committing fix on $RELEASE_BRANCH..."
git commit -m "$COMMIT_MSG"
COMMIT_HASH="$(git rev-parse --short HEAD)"
echo "Created commit $COMMIT_HASH on $RELEASE_BRANCH."

echo "==> Pushing $RELEASE_BRANCH to origin..."
git push origin "$RELEASE_BRANCH"

if [[ -n "$RELEASE_TAG" ]]; then
    echo "==> Tagging $RELEASE_TAG and pushing tag..."
    git tag -a "$RELEASE_TAG" -m "PyBioEdit $RELEASE_TAG — $COMMIT_MSG"
    git push origin "$RELEASE_TAG"
fi

echo "==> Cherry-picking $COMMIT_HASH onto $MAIN_BRANCH..."
git checkout "$MAIN_BRANCH"
git pull --ff-only origin "$MAIN_BRANCH"

if ! git cherry-pick "$COMMIT_HASH"; then
    cat >&2 <<EOF

Cherry-pick conflict on $MAIN_BRANCH while applying $COMMIT_HASH.
Resolve the conflicts, then run:
  git cherry-pick --continue
  git push origin $MAIN_BRANCH
  git checkout $RELEASE_BRANCH
EOF
    exit 1
fi

echo "==> Pushing $MAIN_BRANCH to origin..."
git push origin "$MAIN_BRANCH"

echo "==> Returning to $RELEASE_BRANCH..."
git checkout "$RELEASE_BRANCH"

echo ""
echo "Done!"
echo "  Commit:  $COMMIT_HASH ($COMMIT_MSG)"
echo "  Updated: $RELEASE_BRANCH, $MAIN_BRANCH"
if [[ -n "$RELEASE_TAG" ]]; then
    echo "  Tagged:  $RELEASE_TAG (GitHub Actions release workflow triggered)"
fi
