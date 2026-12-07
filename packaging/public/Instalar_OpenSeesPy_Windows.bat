@echo off
setlocal
cd /d "%~dp0"
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0install_public.ps1" -Motor
set "RESULT=%ERRORLEVEL%"
if not "%RESULT%"=="0" echo Motor opcional nao instalado. Consulte os erros e os termos de utilizacao.
pause
exit /b %RESULT%
