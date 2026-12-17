# Run from a NEW extracted distribution in Windows x64; does not install or accept terms automatically.
param([switch]$SemMotor)
$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot
if ($env:OS -ne 'Windows_NT') { throw 'Windows nativo necessario.' }
$py = Join-Path $PSScriptRoot '.venv/Scripts/python.exe'
if (!(Test-Path -LiteralPath $py -PathType Leaf)) { throw 'Instale primeiro o runtime.' }
$stamp = [guid]::NewGuid().ToString()
$evidence = Join-Path $PSScriptRoot ('evidencia-windows-' + $stamp)
New-Item -ItemType Directory -Path $evidence | Out-Null
$mode = '--runtime-smoke'
$extra = @()
if ($SemMotor) { $mode = '--runtime-smoke-no-engine'; $extra = @('--no-engine') }
& $py -E -s -B -m validacao.qualify_windows --output (Join-Path $evidence 'runtime.json') @extra
if ($LASTEXITCODE -ne 0) { throw 'Ensaio Python falhou.' }
& (Join-Path $PSScriptRoot 'Compilar_Launcher_Windows.ps1')
$exe = Join-Path $PSScriptRoot 'FootingsEC7.exe'
$report = Join-Path $evidence 'launcher.json'
# ProcessStartInfo quotes the path explicitly; no shell or elevated privileges.
$psi = New-Object System.Diagnostics.ProcessStartInfo
$psi.FileName = $exe
$psi.Arguments = $mode + ' "' + $report + '"'
$psi.UseShellExecute = $false
$proc = [System.Diagnostics.Process]::Start($psi)
try {
    $proc.WaitForExit()
    if ($proc.ExitCode -ne 0 -or !(Test-Path -LiteralPath $report)) { throw 'Launcher falhou.' }
} finally { $proc.Dispose() }
$launcher = Get-Content -LiteralPath $report -Raw | ConvertFrom-Json
$expectedVersion = (& $py -E -s -B -c "from footingsec7.data import VERSION; print(VERSION)")
if ($LASTEXITCODE -ne 0 -or [string]::IsNullOrWhiteSpace($expectedVersion)) { throw 'Versao do runtime indisponivel.' }
if ($launcher.status -ne 'PASS' -or $launcher.version -ne $expectedVersion.Trim()) { throw 'Resultado do launcher invalido.' }
Get-FileHash -LiteralPath $exe -Algorithm SHA256 | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $evidence 'launcher-hash.json') -Encoding UTF8
Write-Host "Ensaios nativos de runtime concluidos. Evidencia: $evidence"
Write-Host 'Nao constitui aprovacao regulamentar nem qualificacao final do produto.'
