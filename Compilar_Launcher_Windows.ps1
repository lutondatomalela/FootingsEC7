# Native Windows .NET Framework launcher; does not embed Python or OpenSees.
$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot
if ($env:OS -ne 'Windows_NT') { throw 'Windows nativo necessario.' }
$csc = Join-Path $env:WINDIR 'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
if (!(Test-Path -LiteralPath $csc -PathType Leaf)) { throw 'Compilador .NET Framework x64 indisponivel.' }
$target = Join-Path $PSScriptRoot 'FootingsEC7.exe'
$tmp = Join-Path $PSScriptRoot ('FootingsEC7-build-' + [guid]::NewGuid().ToString() + '.exe')
try {
    & $csc /nologo /target:winexe /platform:x64 /optimize+ /reference:System.Windows.Forms.dll "/win32icon:$PSScriptRoot\footingsec7\FootingsEC7.ico" "/out:$tmp" "$PSScriptRoot\Launcher.cs"
    if ($LASTEXITCODE -ne 0 -or !(Test-Path -LiteralPath $tmp -PathType Leaf)) { throw 'Compilacao falhou.' }
    Move-Item -LiteralPath $tmp -Destination $target -Force
    Get-FileHash -LiteralPath $target -Algorithm SHA256
} finally {
    if (Test-Path -LiteralPath $tmp) { Remove-Item -LiteralPath $tmp -Force }
}
