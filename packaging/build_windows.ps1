# Build an engine-free Windows x64 candidate; native motor installed separately.
param([string]$Python = 'python')
$ErrorActionPreference = 'Stop'
$env:PYTHONIOENCODING = 'utf-8'
Set-Location (Split-Path -Parent $PSScriptRoot)
function Run-Native([string]$Exe, [string[]]$Arguments) {
    & $Exe @Arguments
    if ($LASTEXITCODE -ne 0) { throw "Command failed ($LASTEXITCODE): $Exe $Arguments" }
}
Run-Native $Python @('-c','import struct,sys; assert sys.platform=="win32" and sys.version_info[:2]==(3,12) and struct.calcsize("P")==8')
# CI/source regression with real motor in a separate environment, never packaged.
Run-Native $Python @('-m','venv','.venv-regression')
$testPython = (Resolve-Path '.venv-regression/Scripts/python.exe').Path
Run-Native $testPython @('-m','pip','install','-r','requirements-build-windows.txt')
Run-Native $testPython @('-m','pip','--isolated','install','--index-url','https://pypi.org/simple','--require-hashes','--no-deps','--only-binary=:all:','-r','packaging/opensees-windows-lock.txt')
New-Item -ItemType Directory -Force 'validation' | Out-Null
Run-Native $testPython @('-m','pytest','-q','-ra','--junitxml=validation/pytest-windows.xml')
# Separate clean venv. Refuse to package any installed OpenSeesPy.
Run-Native $Python @('-m','venv','.venv-build-external')
$buildPython = (Resolve-Path '.venv-build-external/Scripts/python.exe').Path
Run-Native $buildPython @('-m','pip','install','-r','requirements-build-windows.txt')
Run-Native $buildPython @('-c','import importlib.util; assert all(importlib.util.find_spec(n) is None for n in ("openseespy","openseespywin","openseespylinux","openseespymac"))')
Run-Native $buildPython @('-m','PyInstaller','--noconfirm','--clean','--onedir','--windowed','--name','FootingsEC7','--icon','footingsec7/FootingsEC7.ico','--add-data','footingsec7/FootingsEC7.ico;footingsec7','--add-data','footingsec7/FootingsEC7_icon.png;footingsec7','--exclude-module','openseespy','--exclude-module','openseespywin','--exclude-module','openseespylinux','--exclude-module','openseespymac','FootingsEC7.py')
$bundle = (Resolve-Path 'dist/FootingsEC7').Path
$exe = Join-Path $bundle 'FootingsEC7.exe'
$forbidden = Get-ChildItem $bundle -Recurse -Force | Where-Object { $_.Name -match '(?i)^(openseespy(win|linux|mac)?([._-]|$)|opensees[.]pyd$|opensees.*[.]dll$)' }
if ($forbidden) { throw "Forbidden bundled motor files: $forbidden" }
$viewer = Join-Path (Split-Path $buildPython) 'pyi-archive_viewer.exe'
$listing = & $viewer -l -r $exe 2>&1
if ($LASTEXITCODE -ne 0) { throw 'Could not inspect PyInstaller archive.' }
$listing | Set-Content 'validation/frozen-archive.txt' -Encoding UTF8
if ($listing -match "(?i)['""]openseespy(win|linux|mac)?([.]|['""])") { throw 'OpenSeesPy found in frozen archive.' }
function Smoke([string]$Mode, [string]$Report) {
    if (Test-Path $Report) { Remove-Item $Report -Force }
    $proc = Start-Process -FilePath $exe -ArgumentList @($Mode, ('"'+$Report+'"')) -PassThru
    if (!$proc.WaitForExit(120000)) { $proc.Kill(); throw "Smoke test timed out: $Mode" }
    if ($proc.ExitCode -ne 0 -or !(Test-Path $Report)) { throw "Frozen smoke failed: $Mode" }
    $record = Get-Content $Report -Raw -Encoding UTF8 | ConvertFrom-Json
    if ($record.status -ne 'PASS') { throw "Frozen smoke did not pass: $Mode" }
    return $record
}
# Isolate LOCALAPPDATA in the build test; never change the real user's motor installation.
$oldLocalAppData = $env:LOCALAPPDATA
$testRoot = Join-Path ([IO.Path]::GetTempPath()) ('FootingsEC7-smoke-'+[Guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Force $testRoot | Out-Null
try {
    $env:LOCALAPPDATA = $testRoot
    $without = Join-Path (Get-Location) 'validation/smoke-without-engine.json'
    $with = Join-Path (Get-Location) 'validation/smoke-external-engine.json'
    $first = Smoke '--runtime-smoke-no-engine' $without
    if ($first.opensees -ne 'NOT_INSTALLED' -or $first.network -ne 'BLOCKED_NO_ENGINE') { throw 'Missing engine guard not demonstrated.' }
    & "$PSScriptRoot/install_external_engine.ps1" -Python $Python -AcceptedTerms
    if ($LASTEXITCODE -ne 0) { throw 'External engine installation failed.' }
    $second = Smoke '--runtime-smoke' $with
    if ($second.network -ne 'OK' -or !$second.engine_origin.StartsWith($testRoot,[StringComparison]::OrdinalIgnoreCase)) { throw 'External network origin/solve not demonstrated.' }
}
finally {
    $env:LOCALAPPDATA = $oldLocalAppData
    Remove-Item -LiteralPath $testRoot -Recurse -Force
}
# Collect third-party license/metadata evidence for the actual build environment.
Run-Native $buildPython @('packaging/collect_notices.py',$bundle)
Copy-Item 'docs/FECHO_RELEASE.md' $bundle
Copy-Item 'packaging/README_WINDOWS.txt' $bundle
Copy-Item 'packaging/Instalar_OpenSeesPy_Windows.bat' $bundle
Copy-Item 'packaging/install_external_engine.ps1' $bundle
Copy-Item 'packaging/opensees-windows-lock.txt' $bundle
Copy-Item 'validation/smoke-*.json' $bundle
Compress-Archive -Path $bundle -DestinationPath 'dist/FootingsEC7-Windows-x64-CANDIDATO.zip' -Force
(Get-FileHash 'dist/FootingsEC7-Windows-x64-CANDIDATO.zip' -Algorithm SHA256).Hash.ToLower() | Set-Content 'validation/bundle-sha256.txt' -Encoding ASCII
