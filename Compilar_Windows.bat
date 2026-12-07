@echo off
setlocal
cd /d "%~dp0"
py -3.12 -m venv .venv
if errorlevel 1 exit /b 1
powershell -NoProfile -ExecutionPolicy Bypass -File packaging\build_windows.ps1 -Python .venv\Scripts\python.exe
if errorlevel 1 (
  echo A compilacao nao foi concluida. Consulte os erros apresentados.
  pause
  exit /b 1
)
echo Distribuicao candidata criada em dist. Conservar a pasta _internal.
pause
