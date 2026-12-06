<#
.SYNOPSIS
Commit a bug fix on main, cherry-pick it onto release/v1.0,
and optionally tag a patch release on release/v1.0.

.DESCRIPTION
Intended location: scripts\release_fix.ps1

.EXAMPLE
.\scripts\release_fix.ps1 -Message "Fix Primer3 Windows bundle"

.EXAMPLE
.\scripts\release_fix.ps1 -m "Fix Primer3 Windows bundle" -t v1.0.2 -a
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

    [string]$MainBranch = "main",

    [string]$ReleaseBranch = "release/v1.0",

    [switch]$SkipTests
)

$ErrorActionPreference = "Stop"
$WorkflowFile = ".github/workflows/build.yml"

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

function Find-Python {
    if (Test-Path ".venv\Scripts\python.exe") {
        return ".venv\Scripts\python.exe"
    } elseif (Test-Path "venv\Scripts\python.exe") {
        return "venv\Scripts\python.exe"
    } elseif (Get-Command python -ErrorAction SilentlyContinue) {
        return "python"
    } elseif (Get-Command py -ErrorAction SilentlyContinue) {
        return "py"
    }
    return $null
}

# Verify inside a Git repository
git rev-parse --is-inside-work-tree *> $null
if ($LASTEXITCODE -ne 0) {
    Write-Error "Must be run inside a Git repository."
    exit 1
}

# Verify current branch
$currentBranch = (git branch --show-current).Trim()
if ($currentBranch -ne $MainBranch) {
    Write-Error "Currently on '$currentBranch'. Switch to '$MainBranch' first:`n  git checkout $MainBranch"
    exit 1
}

# Validate optional tag
if ($Tag -ne "") {
    if (-not $Tag.StartsWith("v")) {
        Write-Error "Tag '$Tag' should start with 'v' (e.g. v1.0.2) to trigger GitHub Releases."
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

$pythonBin = Find-Python

# Validate GitHub Actions workflow YAML before committing
if (Test-Path $WorkflowFile) {
    if ($null -ne $pythonBin) {
        Write-Host "==> Checking YAML syntax ($WorkflowFile)..." -ForegroundColor Cyan
        $yamlCheck = "import sys`ntry:`n    import yaml`nexcept ImportError:`n    print('Warning: PyYAML not installed; skipping YAML syntax check.', file=sys.stderr)`n    sys.exit(0)`nwith open(sys.argv[1], encoding='utf-8') as fh:`n    yaml.safe_load(fh)`nprint('YAML syntax OK: ' + sys.argv[1])"
        Invoke-Checked $pythonBin @("-c", $yamlCheck, $WorkflowFile)
    } else {
        Write-Host "Warning: Python not found; skipping YAML syntax check." -ForegroundColor Yellow
    }
}

# Run test suite using unittest (matches scripts\apply_update.ps1)
if (-not $SkipTests) {
    if ($null -eq $pythonBin) {
        Write-Error "Could not find Python. Activate your virtual environment or re-run with -SkipTests."
        exit 1
    }
    Write-Host "==> Running test suite (unittest)..." -ForegroundColor Cyan
    $prevPythonPath = $env:PYTHONPATH
    $env:PYTHONPATH = "src"
    try {
        Invoke-Checked $pythonBin @("-m", "unittest", "discover", "-s", "tests", "-v")
    } finally {
        $env:PYTHONPATH = $prevPythonPath
    }
}

Write-Host "==> Committing fix on $MainBranch..." -ForegroundColor Cyan
Invoke-Checked git @("commit", "-m", $Message)
$commitHash = (git rev-parse --short HEAD).Trim()
Write-Host "Created commit $commitHash on $MainBranch."

Write-Host "==> Pushing $MainBranch to origin..." -ForegroundColor Cyan
Invoke-Checked git @("push", "origin", $MainBranch)

Write-Host "==> Cherry-picking $commitHash onto $ReleaseBranch..." -ForegroundColor Cyan
Invoke-Checked git @("checkout", $ReleaseBranch)
Invoke-Checked git @("pull", "--ff-only", "origin", $ReleaseBranch)

git cherry-pick $commitHash
if ($LASTEXITCODE -ne 0) {
    Write-Host ""
    Write-Host "Cherry-pick conflict on $ReleaseBranch while applying $commitHash." -ForegroundColor Red
    Write-Host "Resolve the conflicts, then run:" -ForegroundColor Yellow
    Write-Host "  git cherry-pick --continue"
    Write-Host "  git push origin $ReleaseBranch"
    if ($Tag -ne "") {
        Write-Host "  git tag -a $Tag -m `"PyBioEdit $Tag - $Message`""
        Write-Host "  git push origin $Tag"
    }
    Write-Host "  git checkout $MainBranch"
    exit 1
}

Write-Host "==> Pushing $ReleaseBranch to origin..." -ForegroundColor Cyan
Invoke-Checked git @("push", "origin", $ReleaseBranch)

if ($Tag -ne "") {
    Write-Host "==> Tagging $Tag on $ReleaseBranch and pushing tag..." -ForegroundColor Cyan
    Invoke-Checked git @("tag", "-a", $Tag, "-m", "PyBioEdit $Tag - $Message")
    Invoke-Checked git @("push", "origin", $Tag)
}

Write-Host "==> Returning to $MainBranch..." -ForegroundColor Cyan
Invoke-Checked git @("checkout", $MainBranch)

Write-Host ""
Write-Host "Done!" -ForegroundColor Green
Write-Host "  Commit:  $commitHash ($Message)"
Write-Host "  Updated: $MainBranch, $ReleaseBranch"
if ($Tag -ne "") {
    Write-Host "  Tagged:  $Tag on $ReleaseBranch (GitHub Actions release workflow triggered)"
}
