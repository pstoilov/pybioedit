param(
    [Parameter(Mandatory = $true)]
    [string]$UpdatePath
)

$ErrorActionPreference = "Stop"
$RepoRoot = Split-Path -Parent $PSScriptRoot
Set-Location $RepoRoot

if (-not (Test-Path $UpdatePath)) {
    throw "Update file not found: $UpdatePath"
}

$ext = [System.IO.Path]::GetExtension($UpdatePath).ToLowerInvariant()

if ($ext -eq ".patch" -or $ext -eq ".diff") {
    Write-Host "Checking and applying patch: $UpdatePath"
    git apply --check $UpdatePath
    git apply $UpdatePath
} elseif ($ext -eq ".zip") {
    Write-Host "Extracting zip archive: $UpdatePath"
    $tmpDir = Join-Path $env:TEMP ("pybioedit_update_" + [guid]::NewGuid().ToString("N"))
    Expand-Archive -Path $UpdatePath -DestinationPath $tmpDir -Force
    Copy-Item -Path (Join-Path $tmpDir "*") -Destination $RepoRoot -Recurse -Force
    Remove-Item -Path $tmpDir -Recurse -Force
} else {
    throw "Unsupported update format '$ext'. Expected .patch, .diff, or .zip."
}

Write-Host "Running unittest suite..."
$env:PYTHONPATH = "src"
python -m unittest discover -s tests -v

Write-Host "`nCurrent git status:"
git status -s