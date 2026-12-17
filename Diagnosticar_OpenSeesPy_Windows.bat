@echo off
setlocal
cd /d "%~dp0"
if not exist ".venv\Scripts\python.exe" (
  echo Execute primeiro Instalar_FootingsEC7_Windows.bat.
  exit /b 2
)
".venv\Scripts\python.exe" -E -s -B -m validacao.qualify_windows --output "%~dp0qualificacao-windows.json"
set "RESULT=%ERRORLEVEL%"
echo Resultado: %RESULT%. Consulte qualificacao-windows.json.
pause
exit /b %RESULT%
