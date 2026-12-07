# Windows x64 only. No engine binary is distributed by FootingsEC7.
param([string]$Python = '', [switch]$AcceptedTerms)
$ErrorActionPreference = 'Stop'
if (!$AcceptedTerms) {
    Write-Host 'OpenSeesPy: download direto do PyPI oficial, apenas para utilizações autorizadas.'
    Write-Host 'https://openseespydoc.readthedocs.io/en/latest/'
    Write-Host 'https://opensees.github.io/OpenSeesDocumentation/developer/license.html'
    Write-Host 'A utilização/redistribuição comercial pode exigir licença própria.'
    if ((Read-Host 'Li e aceito os termos aplicáveis? Escreva ACEITO') -cne 'ACEITO') { throw 'Instalação cancelada.' }
}
$prefix = @()
if (!$Python) { $Python = 'py'; $prefix = @('-3.12') }
function Run-Python([string[]]$Arguments) {
    & $Python @prefix @Arguments
    if ($LASTEXITCODE -ne 0) { throw "Python falhou ($LASTEXITCODE). Confirme Python 3.12 x64 e Visual C++ Redistributable." }
}
Run-Python @('-c','import sys,struct; assert sys.platform=="win32" and sys.version_info[:2]==(3,12) and struct.calcsize("P")==8')
if (!$env:LOCALAPPDATA -or !( [IO.Path]::IsPathRooted($env:LOCALAPPDATA) )) { throw 'LOCALAPPDATA inválido.' }
$parent = Join-Path $env:LOCALAPPDATA 'FootingsEC7/engine'
$target = Join-Path $parent '3.8.0.0'
$lock = Join-Path $PSScriptRoot 'opensees-windows-lock.txt'
if (!(Test-Path $lock -PathType Leaf)) { throw 'Falta o manifesto de dependências OpenSeesPy.' }
New-Item -ItemType Directory -Force $parent | Out-Null
if (Test-Path $target) {
    Write-Host "Instalação existente: $target"
    Write-Host 'Para reinstalar, feche o programa e renomeie esta pasta antes de repetir.'
    exit 0
}
$stage = Join-Path $parent ('.stage-' + [Guid]::NewGuid().ToString('N'))
try {
    Run-Python @('-m','pip','--isolated','install','--index-url','https://pypi.org/simple','--no-deps','--only-binary=:all:','--require-hashes','--target',$stage,'-r',$lock)
    Run-Python @('-I','-c','import sys, pathlib; sys.path.insert(0,sys.argv[1]); import openseespy.opensees as o; assert o.version().startswith("3.8.0"); assert pathlib.Path(o.__file__).resolve().is_relative_to(pathlib.Path(sys.argv[1]).resolve()); o.wipe(); print("OpenSeesPy",o.version())',$stage)
    Move-Item -LiteralPath $stage -Destination $target -ErrorAction Stop
    Write-Host "Motor instalado em $target. Feche e volte a abrir FootingsEC7.exe."
}
finally {
    if (Test-Path $stage) { Remove-Item -LiteralPath $stage -Recurse -Force }
}
