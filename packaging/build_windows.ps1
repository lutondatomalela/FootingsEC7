# Execute on native Windows x64, with Python 3.12 and VC++ runtime installed.
# Build candidate only. Does not publish to GitHub Releases.
param([switch]$SkipRegression, [string]$Python = 'python')
$ErrorActionPreference = 'Stop'
# Preserve readable Portuguese diagnostics without changing the native file encoding defaults.
$env:PYTHONIOENCODING = 'utf-8'
Set-Location (Split-Path -Parent $PSScriptRoot)
function Run-Native([string]$Exe, [string[]]$Arguments) {
    & $Exe @Arguments
    if ($LASTEXITCODE -ne 0) { throw "Command failed ($LASTEXITCODE): $Exe $Arguments" }
}
Run-Native $Python @('-c','import struct,sys; assert sys.platform=="win32" and sys.version_info[:2]==(3,12) and struct.calcsize("P")==8')
Run-Native $Python @('-m','venv','.venv-build')
$python = (Resolve-Path '.venv-build/Scripts/python.exe').Path
Run-Native $python @('-c','import struct,sys; assert sys.platform=="win32" and sys.version_info[:2]==(3,12) and struct.calcsize("P")==8')
Run-Native $python @('-m','pip','install','-r','requirements-build-windows.txt')
if (!$SkipRegression) { Run-Native $python @('-m','pytest','-q','-ra') }
Run-Native $python @('-m','PyInstaller','--noconfirm','--clean','--onedir','--windowed','--name','FootingsEC7','--icon','footingsec7/FootingsEC7.ico','--add-data','footingsec7/FootingsEC7.ico;footingsec7','--add-data','footingsec7/FootingsEC7_icon.png;footingsec7','--collect-all','openseespy','--collect-all','openseespywin','--hidden-import','openseespy.opensees','FootingsEC7.py')
$exe = (Resolve-Path 'dist/FootingsEC7/FootingsEC7.exe').Path
$report = Join-Path (Get-Location) 'dist/runtime-smoke.json'
if (Test-Path $report) { Remove-Item $report -Force }
$proc = Start-Process -FilePath $exe -ArgumentList @('--runtime-smoke', ('"'+$report+'"')) -PassThru -Wait
if ($proc.ExitCode -ne 0 -or !(Test-Path $report)) { throw 'Frozen application smoke test failed' }
$smoke = Get-Content $report -Raw -Encoding UTF8 | ConvertFrom-Json
if ($smoke.status -ne 'PASS') { throw 'Frozen application smoke test did not pass' }
Copy-Item 'docs/FECHO_RELEASE.md' 'dist/FootingsEC7/FECHO_RELEASE.md'
Copy-Item $report 'dist/FootingsEC7/runtime-smoke.json'
Compress-Archive -Path 'dist/FootingsEC7' -DestinationPath 'dist/FootingsEC7-Windows-x64-CANDIDATO.zip' -Force
Get-FileHash 'dist/FootingsEC7-Windows-x64-CANDIDATO.zip' -Algorithm SHA256 | Format-List
