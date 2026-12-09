param(
    [Parameter(Mandatory = $true)][string]$RunId,
    [string]$Install = 'C:\Program Files\USGS\phreeqc-3.8.6-17100-x64',
    [string]$Julia = 'julia',
    [string]$Python = 'python',
    [string]$CleanTemp = 'C:\Users\user\AppData\Local\Temp'
)
$ErrorActionPreference = 'Stop'
if ($CleanTemp -match '[\s#]' -or -not (Test-Path -LiteralPath $CleanTemp -PathType Container)) {
    throw 'CleanTemp must be an existing directory with no spaces or #'
}
$env:TEMP = $CleanTemp
$env:TMP = $CleanTemp
$env:JULIA_DEPOT_PATH = 'E:\01_projects\GeoChem.jl\.julia_depot;C:\Users\user\.julia'
$env:JULIA_LOAD_PATH = '@;@stdlib'
$env:JULIA_PKG_OFFLINE = 'true'

$run = Join-Path $PSScriptRoot "runs/$RunId"
$repo = Split-Path (Split-Path $PSScriptRoot -Parent) -Parent
Push-Location -LiteralPath $repo
try {
    & $Python -B "$PSScriptRoot/reference.py" --install $Install $RunId
    if ($LASTEXITCODE -ne 0) { throw "PHREEQC reference generation failed ($LASTEXITCODE)" }
    & $Julia --startup-file=no --project=. "$PSScriptRoot/run_geochem.jl" $run
    if ($LASTEXITCODE -ne 0) { throw "GeoChem runner failed ($LASTEXITCODE)" }
    & $Python -B "$PSScriptRoot/compare.py" $run
    if ($LASTEXITCODE -ne 0) { throw "Comparison failed ($LASTEXITCODE)" }
}
finally {
    Pop-Location
}
