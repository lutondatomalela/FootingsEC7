@echo off
setlocal
cd /d "%~dp0"
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0install_external_engine.ps1"
set "RESULT=%ERRORLEVEL%"
if not "%RESULT%"=="0" echo Confirme Python 3.12 x64, Internet e o Visual C++ Redistributable.
pause
exit /b %RESULT%
