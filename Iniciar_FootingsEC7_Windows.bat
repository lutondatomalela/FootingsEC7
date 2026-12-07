@echo off
setlocal EnableExtensions
cd /d "%~dp0"
if not exist ".venv\Scripts\python.exe" goto no_env
".venv\Scripts\python.exe" -c "import sys,struct;assert sys.version_info[:2] == (3,12) and struct.calcsize('P')*8 == 64" >nul 2>&1
if errorlevel 1 goto wrong_env
".venv\Scripts\python.exe" "FootingsEC7.py" %*
if errorlevel 1 (
 echo.
 echo O programa terminou com erro.
 echo Execute Diagnosticar_OpenSeesPy_Windows.bat.
 pause
)
exit /b %errorlevel%
:no_env
echo O ambiente privado .venv nao existe.
echo Execute primeiro Instalar_OpenSeesPy_Windows.bat.
pause
exit /b 1
:wrong_env
echo O .venv nao utiliza Python 3.12 x64.
echo Renomeie .venv para .venv_antiga e reinstale.
pause
exit /b 2
