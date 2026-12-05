<#
.SYNOPSIS
Commit a bug fix on release/v1.0, optionally tag a patch release,
and cherry-pick the fix onto main.

.DESCRIPTION
Intended location: scripts\release_fix.ps1

.EXAMPLE
.\scripts\release_fix.ps1 -Message "Fix Primer3 Windows bundle"

.EXAMPLE
.\scripts\release_fix.ps1 -m "Fix Primer3 Windows bundle" -t v1.0.1 -a
#>

[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)]
    [Alias("m")]
    [string]$Message,

    [Alias("t")]
    [string]$Tag = "",

    [Alias("a")]
    [switch]$All,

    [string]$ReleaseBranch = "release/v1.0",

    [string]$MainBranch = "main",

    [switch]$SkipTests
)

$ErrorActionPreference = "Stop"

function Invoke-Checked {
    param(
        [Parameter(Mandatory = $true)]
        [string]$FilePath,
        [string[]]$Arguments = @()
    )
    & $FilePath @Arguments
    if ($LASTEXITCODE -ne 0) {
        throw "Command failed with exit code ${LASTEXITCODE}: $FilePath $($Arguments -join ' ')"
    }
}

# Verify inside a Git repository
git rev-parse --is-inside-work-tree *> $null
if ($LASTEXITCODE -ne 0) {
    Write-Error "Must be run inside a Git repository."
    exit 1
}

# Verify current branch
$currentBranch = (git branch --show-current).Trim()
if ($currentBranch -ne $ReleaseBranch) {
    Write-Error "Currently on '$currentBranch'. Switch to '$ReleaseBranch' first:`n  git checkout $ReleaseBranch"
    exit 1
}

# Validate optional tag
if ($Tag -ne "") {
    if (-not $Tag.StartsWith("v")) {
        Write-Error "Tag '$Tag' should start with 'v' (e.g. v1.0.1) to trigger GitHub Releases."
        exit 1
    }
    git rev-parse -q --verify "refs/tags/$Tag" *> $null
    if ($LASTEXITCODE -eq 0) {
        Write-Error "Tag '$Tag' already exists locally."
        exit 1
    }
}

# Stage all if requested
if ($All) {
    Invoke-Checked git @("add", "-A")
}

# Ensure there are staged changes
git diff --cached --quiet
if ($LASTEXITCODE -eq 0) {
    Write-Host "No staged changes to commit." -ForegroundColor Red
    Write-Host "Stage files with 'git add <files>' or re-run with '-All' (-a)." -ForegroundColor Yellow
    git status --short
    exit 1
}

# Run test suite using unittest (matches scripts\apply_update.ps1)
if (-not $SkipTests) {
    Write-Host "==> Running test suite (unittest)..." -ForegroundColor Cyan
    $prevPythonPath = $env:PYTHONPATH
    $env:PYTHONPATH = "src"
    try {
        if (Test-Path ".venv\Scripts\python.exe") {
            Invoke-Checked ".venv\Scripts\python.exe" @("-m", "unittest", "discover", "-s", "tests", "-v")
        } elseif (Test-Path "venv\Scripts\python.exe") {
            Invoke-Checked "venv\Scripts\python.exe" @("-m", "unittest", "discover", "-s", "tests", "-v")
        } elseif (Get-Command python -ErrorAction SilentlyContinue) {
            Invoke-Checked python @("-m", "unittest", "discover", "-s", "tests", "-v")
        } elseif (Get-Command py -ErrorAction SilentlyContinue) {
            Invoke-Checked py @("-m", "unittest", "discover", "-s", "tests", "-v")
        } else {
            Write-Error "Could not find Python. Activate your virtual environment or re-run with -SkipTests."
            exit 1
        }
    } finally {
        $env:PYTHONPATH = $prevPythonPath
    }
}

Write-Host "==> Committing fix on $ReleaseBranch..." -ForegroundColor Cyan
Invoke-Checked git @("commit", "-m", $Message)
$commitHash = (git rev-parse --short HEAD).Trim()
Write-Host "Created commit $commitHash on $ReleaseBranch."

Write-Host "==> Pushing $ReleaseBranch to origin..." -ForegroundColor Cyan
Invoke-Checked git @("push", "origin", $ReleaseBranch)

if ($Tag -ne "") {
    Write-Host "==> Tagging $Tag and pushing tag..." -ForegroundColor Cyan
    Invoke-Checked git @("tag", "-a", $Tag, "-m", "PyBioEdit $Tag - $Message")
    Invoke-Checked git @("push", "origin", $Tag)
}

Write-Host "==> Cherry-picking $commitHash onto $MainBranch..." -ForegroundColor Cyan
Invoke-Checked git @("checkout", $MainBranch)
Invoke-Checked git @("pull", "--ff-only", "origin", $MainBranch)

git cherry-pick $commitHash
if ($LASTEXITCODE -ne 0) {
    Write-Host ""
    Write-Host "Cherry-pick conflict on $MainBranch while applying $commitHash." -ForegroundColor Red
    Write-Host "Resolve the conflicts, then run:" -ForegroundColor Yellow
    Write-Host "  git cherry-pick --continue"
    Write-Host "  git push origin $MainBranch"
    Write-Host "  git checkout $ReleaseBranch"
    exit 1
}

Write-Host "==> Pushing $MainBranch to origin..." -ForegroundColor Cyan
Invoke-Checked git @("push", "origin", $MainBranch)

Write-Host "==> Returning to $ReleaseBranch..." -ForegroundColor Cyan
Invoke-Checked git @("checkout", $ReleaseBranch)

Write-Host ""
Write-Host "Done!" -ForegroundColor Green
Write-Host "  Commit:  $commitHash ($Message)"
Write-Host "  Updated: $ReleaseBranch, $MainBranch"
if ($Tag -ne "") {
    Write-Host "  Tagged:  $Tag (GitHub Actions release workflow triggered)"
}
