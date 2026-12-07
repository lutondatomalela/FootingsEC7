@echo off
setlocal EnableExtensions
cd /d "%~dp0"
if not exist ".venv\Scripts\python.exe" (
 echo Ambiente .venv nao encontrado. Execute Instalar_OpenSeesPy_Windows.bat.
 pause
 exit /b 1
)
".venv\Scripts\python.exe" "tools\diagnosticar_opensees.py"
set "RESULTADO=%errorlevel%"
pause
exit /b %RESULTADO%
