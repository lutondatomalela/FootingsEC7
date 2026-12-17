# Windows x64. Downloads dependencies from their respective distributors, not from FootingsEC7.
param([string]$Python = '', [switch]$Motor, [switch]$AcceptedTerms)
$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot
$env:PYTHONIOENCODING = 'utf-8'
$prefix = @()
if (!$Python) { $Python = 'py'; $prefix = @('-3.12') }
function Run-Base([string[]]$Arguments) {
    & $Python @prefix @Arguments
    if ($LASTEXITCODE -ne 0) { throw "Python falhou ($LASTEXITCODE). Instale Python 3.12 x64 e Visual C++ Redistributable x64." }
}
function Run-Venv([string[]]$Arguments) {
    & $venvPy @Arguments
    if ($LASTEXITCODE -ne 0) { throw "Dependencia ou validacao falhou ($LASTEXITCODE)." }
}
if ($Motor -and !$AcceptedTerms) {
    Write-Host 'OpenSeesPy e um motor opcional sujeito aos termos do titular:'
    Write-Host 'https://openseespydoc.readthedocs.io/en/latest/'
    Write-Host 'https://opensees.github.io/OpenSeesDocumentation/developer/license.html'
    Write-Host 'A instalacao nao concede direitos adicionais de uso ou redistribuicao.'
    if ((Read-Host 'Li e aceito os termos aplicaveis? Escreva ACEITO') -cne 'ACEITO') { throw 'Instalacao cancelada.' }
}
$venv = Join-Path $PSScriptRoot '.venv'
$venvPy = Join-Path $venv 'Scripts/python.exe'
$marker = Join-Path $venv 'footings-ready.txt'
# Invalidate readiness before any installation/repair that might fail.
if (Test-Path $marker) { Remove-Item -LiteralPath $marker -Force }
if (!(Test-Path $venvPy -PathType Leaf)) {
    Run-Base @('-c','import sys,struct; assert sys.platform==''win32'' and sys.version_info[:2]==(3,12) and struct.calcsize(''P'')==8')
    Run-Base @('-m','venv',$venv)
}
Run-Venv @('-c','import sys,struct; assert sys.platform==''win32'' and sys.version_info[:2]==(3,12) and struct.calcsize(''P'')==8')
$lock = Join-Path $PSScriptRoot 'requirements-windows-public.lock'
Run-Venv @('-m','pip','--isolated','install','--index-url','https://pypi.org/simple','--no-deps','--only-binary=:all:','--require-hashes','-r',$lock)
Run-Venv @('-m','pip','check')
Run-Venv @('-E','-s','-c','import tkinter,numpy,scipy,shapely,openpyxl,reportlab,PIL; print(''Runtime OK; GEOS'',shapely.geos_version_string)')
if ($Motor) {
    $engineLock = Join-Path $PSScriptRoot 'opensees-windows-lock.txt'
    Run-Venv @('-m','pip','--isolated','install','--index-url','https://pypi.org/simple','--no-deps','--only-binary=:all:','--require-hashes','-r',$engineLock)
    Run-Venv @('-m','pip','check')
    Run-Venv @('-E','-s','-c','import openseespy.opensees as o; assert o.version().startswith(''3.8.0''); o.wipe(); print(''OpenSeesPy'',o.version())')
}
# Publish readiness only after every requested step passed.
'FootingsEC7 3.0.0 base runtime ready' | Set-Content -LiteralPath $marker -Encoding ASCII
Write-Host 'Instalacao concluida. Execute Iniciar_FootingsEC7_Windows.bat.'
