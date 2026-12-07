@echo off
setlocal EnableExtensions
cd /d "%~dp0"
title FootingsEC7 - Preparar OpenSeesPy Windows

echo ========================================================
echo FootingsEC7 - instalacao do OpenSeesPy 3.8 no Windows
echo Python 3.12 x64 - ambiente privado .venv
echo ========================================================
echo.

call :find_py312
if defined PY312 goto prepare
echo Python 3.12 de 64 bits nao foi encontrado.
echo O Python 3.13 pode continuar instalado, sem alteracoes.
echo.
where winget >nul 2>&1
if errorlevel 1 goto manual
echo O Windows Package Manager (winget) esta disponivel.
echo Pode instalar Python 3.12 automaticamente nesta conta.
choice /C SN /N /M "Instalar Python 3.12 x64 agora? [S/N] "
if errorlevel 2 goto manual
winget install --id Python.Python.3.12 -e --source winget --accept-package-agreements --accept-source-agreements
if errorlevel 1 goto manual
call :find_py312
if not defined PY312 goto after_install

goto prepare

:find_py312
set "PY312="
where py >nul 2>&1
if not errorlevel 1 (
  py -3.12 -c "import sys,struct;assert sys.version_info[:2] == (3,12) and struct.calcsize('P')*8 == 64" >nul 2>&1
  if not errorlevel 1 set "PY312=py -3.12"
)
if defined PY312 exit /b 0
if exist "%LOCALAPPDATA%\Programs\Python\Python312\python.exe" (
  "%LOCALAPPDATA%\Programs\Python\Python312\python.exe" -c "import sys,struct;assert sys.version_info[:2] == (3,12) and struct.calcsize('P')*8 == 64" >nul 2>&1
  if not errorlevel 1 set PY312="%LOCALAPPDATA%\Programs\Python\Python312\python.exe"
)
if defined PY312 exit /b 0
if exist "%ProgramFiles%\Python312\python.exe" (
  "%ProgramFiles%\Python312\python.exe" -c "import sys,struct;assert sys.version_info[:2] == (3,12) and struct.calcsize('P')*8 == 64" >nul 2>&1
  if not errorlevel 1 set PY312="%ProgramFiles%\Python312\python.exe"
)
exit /b 0

:prepare
echo.
echo Python 3.12 x64 localizado: %PY312%
%PY312% --version
if exist ".venv\Scripts\python.exe" (
  ".venv\Scripts\python.exe" -c "import sys,struct;assert sys.version_info[:2] == (3,12) and struct.calcsize('P')*8 == 64" >nul 2>&1
  if errorlevel 1 goto wrong_venv
) else (
  echo A criar ambiente virtual .venv...
  %PY312% -m venv ".venv"
  if errorlevel 1 goto fail
)
set "PYTHON=%CD%\.venv\Scripts\python.exe"
echo.
echo A instalar dependencias no ambiente privado...
"%PYTHON%" -m pip install --upgrade pip
if errorlevel 1 goto fail
"%PYTHON%" -m pip install -r requirements.txt
if errorlevel 1 goto fail
"%PYTHON%" -m pip install "openseespy==3.8.0.0" "openseespywin==3.8.0.0"
if errorlevel 1 goto fail
echo.
echo A executar benchmark com o motor OpenSeesPy real...
"%PYTHON%" "tools\diagnosticar_opensees.py"
if errorlevel 1 goto dll_failed
echo.
echo ========================================================
echo OPENSees_OK - instalacao e benchmark concluidos.
echo Execute Iniciar_FootingsEC7_Windows.bat
 echo ========================================================
pause
exit /b 0

:wrong_venv
echo.
echo ERRO: a pasta .venv existente nao utiliza Python 3.12 x64.
echo Renomeie .venv para .venv_antiga e execute o instalador de novo.
echo Nenhum ambiente existente foi apagado.
pause
exit /b 2

:after_install
echo.
echo Python 3.12 parece ter sido instalado mas nao foi localizado nesta sessao.
echo Feche o terminal, abra outro e execute de novo este instalador.
py -0p 2>nul
pause
exit /b 2

:manual
echo.
echo Instalacao automatica nao concluida.
echo Abra o PowerShell e execute:
echo winget install --id Python.Python.3.12 -e --source winget
echo.
echo Ou use https://www.python.org/downloads/windows/
echo Instale o Python 3.12 x64. Nao remova o Python 3.13.
echo Depois confirme com: py -3.12 --version
echo Finalmente, execute este instalador de novo.
pause
exit /b 1

:dll_failed
echo.
echo ERRO: o OpenSeesPy foi instalado mas falhou o benchmark nativo.
echo Instale/atualize o Microsoft Visual C++ Redistributable x64:
echo https://learn.microsoft.com/cpp/windows/latest-supported-vc-redist
echo Depois execute Diagnosticar_OpenSeesPy_Windows.bat
pause
exit /b 2

:fail
echo.
echo ERRO: falha ao criar o ambiente ou instalar dependencias.
echo Confirme Internet, antivirus e permissoes na pasta.
pause
exit /b 1
