@echo off
setlocal EnableExtensions
cd /d "%~dp0"
if "%~1"=="" (
  echo Arraste o ficheiro JSON de projeto para este .bat, ou indique o caminho completo.
  echo Exemplo: Auditar_Projeto_Antes_Recalculo_Windows.bat "C:\Projetos\EXEMPLO.json"
  pause
  exit /b 2
)
set "PROJECT=%~1"
if exist ".venv\Scripts\python.exe" (
  ".venv\Scripts\python.exe" tools\auditar_projeto_v2.py "%PROJECT%" --backup
) else (
  where py >nul 2>&1
  if errorlevel 1 (
    python tools\auditar_projeto_v2.py "%PROJECT%" --backup
  ) else (
    py -3 tools\auditar_projeto_v2.py "%PROJECT%" --backup
  )
)
set "RC=%ERRORLEVEL%"
echo.
if %RC% GEQ 2 echo Existem impedimentos ou erros: consulte 00_AUDITORIA_ENTRADA.md.
if %RC% EQU 0 echo Auditoria estatica concluida. Isto NAO significa aprovacao EC7/EC2.
pause
exit /b %RC%
