@echo off
setlocal
cd /d "%~dp0"
if not exist ".venv\footings-ready.txt" goto missing
findstr /x /l /c:"FootingsEC7 3.1.0 base runtime ready" ".venv\footings-ready.txt" >nul
if errorlevel 1 goto missing
if not exist ".venv\Scripts\python.exe" goto missing
".venv\Scripts\python.exe" -E -s -B FootingsEC7.py %*
set "RESULT=%ERRORLEVEL%"
if not "%RESULT%"=="0" if "%~1"=="" pause
exit /b %RESULT%
:missing
echo Execute primeiro Instalar_FootingsEC7_Windows.bat.
if "%~1"=="" pause
exit /b 2
