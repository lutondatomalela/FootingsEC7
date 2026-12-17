@echo off
setlocal
cd /d "%~dp0"
if not exist "FootingsEC7.exe" (
  echo Executavel nao encontrado. Extraia a distribuicao completa.
  pause
  exit /b 2
)
FootingsEC7.exe --r03c-gui
exit /b %ERRORLEVEL%
