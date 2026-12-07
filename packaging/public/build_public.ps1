# Build and validate the public launcher package without redistributing any wheels or runtimes.
param([string]$Python = 'python')
$ErrorActionPreference = 'Stop'
$env:PYTHONIOENCODING = 'utf-8'
Set-Location (Split-Path -Parent (Split-Path -Parent $PSScriptRoot))
$root = (Get-Location).Path
$out = Join-Path $root 'public-release'
$stage = Join-Path $out 'test path with spaces/FootingsEC7'
$validation = Join-Path $out 'validation'
if (Test-Path $out) { throw 'public-release already exists; use a clean checkout.' }
New-Item -ItemType Directory -Force $stage,$validation | Out-Null
# Copy only the tracked application tree and source entry point; no private data or wheel files.
$files = @(git ls-files -- footingsec7 FootingsEC7.py)
if ($LASTEXITCODE -ne 0 -or $files.Count -lt 2) { throw 'Cannot enumerate source files.' }
foreach ($f in $files) {
    $dest = Join-Path $stage $f
    New-Item -ItemType Directory -Force (Split-Path -Parent $dest) | Out-Null
    Copy-Item -LiteralPath (Join-Path $root $f) -Destination $dest
}
foreach ($name in @('install_public.ps1','Instalar_FootingsEC7_Windows.bat','Instalar_OpenSeesPy_Windows.bat','README_WINDOWS.txt','Launcher.cs')) {
    Copy-Item -LiteralPath (Join-Path $PSScriptRoot $name) -Destination $stage
}
Copy-Item 'packaging/opensees-windows-lock.txt' $stage
Copy-Item 'docs/FECHO_RELEASE.md' $stage
& $Python 'packaging/public/generate_lock.py' (Join-Path $stage 'requirements-windows-public.lock')
if ($LASTEXITCODE -ne 0) { throw 'Could not generate locked wheel hashes.' }
$csc = Join-Path $env:WINDIR 'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
if (!(Test-Path $csc -PathType Leaf)) { throw 'System .NET Framework compiler not available.' }
$exe = Join-Path $stage 'FootingsEC7.exe'
$icon = Join-Path $stage 'footingsec7/FootingsEC7.ico'
$launcher = Join-Path $stage 'Launcher.cs'
& $csc /nologo /target:winexe /platform:x64 /optimize+ /reference:System.Windows.Forms.dll "/win32icon:$icon" "/out:$exe" $launcher
if ($LASTEXITCODE -ne 0 -or !(Test-Path $exe -PathType Leaf)) { throw 'Native launcher compilation failed.' }
$pythonPath = (Get-Command $Python -ErrorAction Stop).Source
function Run-Smoke([string]$mode,[string]$filename) {
    $report = Join-Path $validation $filename
    $p = Start-Process -FilePath $exe -ArgumentList @($mode, ('"'+$report+'"')) -PassThru
    if (!$p.WaitForExit(120000)) { $p.Kill(); throw "Launcher smoke timeout: $mode" }
    if ($p.ExitCode -ne 0 -or !(Test-Path $report)) {
        if (Test-Path $report) { Get-Content $report -Raw -Encoding UTF8 | Write-Host }
        throw "Launcher smoke failed: $mode"
    }
    $r = Get-Content $report -Raw -Encoding UTF8 | ConvertFrom-Json
    if ($r.status -ne 'PASS') { throw "Launcher smoke failed: $mode" }
    return $r
}
Push-Location $stage
try {
    # Exercise the same Windows PowerShell 5.1 and py launcher as the distributed BAT files.
    $legacy = Join-Path $env:WINDIR 'System32/WindowsPowerShell/v1.0/powershell.exe'
    & $legacy -NoProfile -Command '$PSVersionTable.PSVersion.ToString()'
    if ($LASTEXITCODE -ne 0) { throw 'Windows PowerShell 5.1 unavailable.' }
    & $legacy -NoProfile -ExecutionPolicy Bypass -File (Join-Path $stage 'install_public.ps1')
    if ($LASTEXITCODE -ne 0) { throw 'Base installer failed in Windows PowerShell 5.1.' }
    $without = Run-Smoke '--runtime-smoke-no-engine' 'smoke-without-engine.json'
    if ($without.opensees -ne 'NOT_INSTALLED' -or $without.network -ne 'BLOCKED_NO_ENGINE') { throw 'Missing-engine guard not demonstrated.' }
    & $legacy -NoProfile -ExecutionPolicy Bypass -File (Join-Path $stage 'install_public.ps1') -Motor -AcceptedTerms
    if ($LASTEXITCODE -ne 0) { throw 'Motor installer failed in Windows PowerShell 5.1.' }
    $with = Run-Smoke '--runtime-smoke' 'smoke-with-engine.json'
    if ($with.network -ne 'OK' -or !$with.engine_origin.StartsWith((Join-Path $stage '.venv'),[StringComparison]::OrdinalIgnoreCase)) { throw 'Separate engine solve not demonstrated.' }
}
finally { Pop-Location }
# Real full regression on the same installed runtime, never skip tests.
$venvPy = Join-Path $stage '.venv/Scripts/python.exe'
& $venvPy -m pip --isolated install --index-url https://pypi.org/simple 'pytest==9.2.0'
if ($LASTEXITCODE -ne 0) { throw 'Test dependencies failed.' }
& $venvPy -m pytest -q -ra "--junitxml=$(Join-Path $validation 'pytest-windows.xml')"
if ($LASTEXITCODE -ne 0) { throw 'Regression failed.' }
[xml]$tests = Get-Content (Join-Path $validation 'pytest-windows.xml') -Raw
$suites = @($tests.testsuites.testsuite)
if (($suites | Measure-Object -Property tests -Sum).Sum -lt 852 -or ($suites | Measure-Object -Property skipped -Sum).Sum -ne 0) { throw 'Incomplete regression coverage.' }
& $venvPy -m pip freeze --all | Set-Content (Join-Path $validation 'runtime-versions.txt') -Encoding UTF8
if ($LASTEXITCODE -ne 0) { throw 'Runtime inventory failed.' }
Remove-Item -LiteralPath (Join-Path $stage '.venv') -Recurse -Force
Get-ChildItem -LiteralPath $stage -Recurse -Directory -Force | Where-Object Name -eq '__pycache__' | Sort-Object FullName -Descending | Remove-Item -Recurse -Force
# Reject every third-party binary/package and untracked cache in the delivered tree.
$bad = @(Get-ChildItem -LiteralPath $stage -Recurse -File -Force | Where-Object {
    $_.Extension -in @('.dll','.pyd','.whl','.pyc','.so','.lib','.a','.msi') -or
    ($_.Extension -eq '.exe' -and $_.FullName -ne $exe)
})
if ($bad.Count -gt 0) { throw "Unexpected binary/cache in public package: $bad" }
Copy-Item (Join-Path $validation 'smoke-*.json') $stage
$archive = Join-Path $out 'FootingsEC7-v2.2.1-candidate.1-Windows-x64.zip'
Compress-Archive -LiteralPath $stage -DestinationPath $archive -CompressionLevel Optimal
$hash = (Get-FileHash $archive -Algorithm SHA256).Hash.ToLowerInvariant()
"$hash  $([IO.Path]::GetFileName($archive))" | Set-Content (Join-Path $out 'SHA256SUMS.txt') -Encoding ASCII
Write-Host "Public package: $archive"
Write-Host "SHA256: $hash"
