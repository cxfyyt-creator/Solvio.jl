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
$repo = Split-Path (Split-Path $PSScriptRoot -Parent) -Parent
$run = Join-Path $PSScriptRoot "runs/$RunId"
$protected = @('src','database','tools','test/benchmarks','test/benchmarks_ext','test/runtests.jl')
$gitOptions = @('-c',"safe.directory=$($repo.Replace('\','/'))",'-c','core.excludesFile=','-c','core.autocrlf=false')
$locked = @('database/phreeqc.json','test/benchmarks')
Push-Location -LiteralPath $repo
try {
    $head = git @gitOptions rev-parse HEAD
    if ($LASTEXITCODE -ne 0) { throw 'Cannot determine Git baseline' }
    git @gitOptions diff --exit-code HEAD -- @locked
    if ($LASTEXITCODE -ne 0) { throw 'Locked benchmark inputs differ from HEAD' }
    $before = (git @gitOptions diff --binary $head -- @protected) -join [Environment]::NewLine
    if ($LASTEXITCODE -ne 0) { throw 'Cannot record source baseline' }
    & $Python -X utf8 -B "$PSScriptRoot/reference.py" --install $Install $RunId
    if ($LASTEXITCODE -ne 0) { throw "PHREEQC references or independent replay failed ($LASTEXITCODE)" }
    & $Julia --startup-file=no -t 1 --project=. "$PSScriptRoot/run_geochem.jl" $run
    if ($LASTEXITCODE -ne 0) { throw "GeoChem runner failed ($LASTEXITCODE)" }
    & $Julia --startup-file=no -t 1 --project=. "$PSScriptRoot/diagnose_models.jl" $run
    if ($LASTEXITCODE -ne 0) { throw "Model controls failed ($LASTEXITCODE)" }
    & $Python -X utf8 -B "$PSScriptRoot/compare.py" $run
    if ($LASTEXITCODE -ne 0) { throw "Comparison failed ($LASTEXITCODE)" }
    $after = (git @gitOptions diff --binary $head -- @protected) -join [Environment]::NewLine
    if ($LASTEXITCODE -ne 0 -or $before -cne $after) { throw 'Protected paths changed during the run' }
    Write-Output 'PROTECTED_BASELINE_UNCHANGED=1'
}
finally {
    Pop-Location
}
