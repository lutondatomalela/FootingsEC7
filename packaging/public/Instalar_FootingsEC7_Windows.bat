@echo off
setlocal
cd /d "%~dp0"
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0install_public.ps1"
set "RESULT=%ERRORLEVEL%"
if not "%RESULT%"=="0" echo Confirme Python 3.12 x64, Visual C++ Redistributable, Internet e permissoes de escrita na pasta.
pause
exit /b %RESULT%
