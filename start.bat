@echo off
setlocal EnableExtensions
title BioLens - Local Bioinformatics Workbench
cd /d "%~dp0"

REM ---------------------------------------------------------------------------
REM BioLens one-click launcher (Windows).
REM IMPORTANT: never call plain "python" here. The system Python on PATH does
REM not have fastapi/uvicorn/numpy installed -> "ModuleNotFoundError: uvicorn".
REM Always run the app with the project virtualenv interpreter below.
REM ---------------------------------------------------------------------------
set "PY=%CD%\.venv\Scripts\python.exe"
if not exist "%PY%" goto bootstrap

:ready
REM Project-local temp/cache dirs avoid Windows TEMP permission problems and
REM keep matplotlib / snakemake caches reproducible across runs.
set "BIOLENS_TMP=%CD%\.venv\_tmp"
set "BIOLENS_CACHE=%CD%\.venv\_cache"
if not exist "%BIOLENS_TMP%" mkdir "%BIOLENS_TMP%" >nul
if not exist "%BIOLENS_CACHE%\matplotlib" mkdir "%BIOLENS_CACHE%\matplotlib" >nul
set "TMP=%BIOLENS_TMP%"
set "TEMP=%BIOLENS_TMP%"
set "TMPDIR=%BIOLENS_TMP%"
set "MPLCONFIGDIR=%BIOLENS_CACHE%\matplotlib"
set "XDG_CACHE_HOME=%BIOLENS_CACHE%"
set "LOCALAPPDATA=%BIOLENS_CACHE%"
set "PYTHONPATH=%CD%"
set "PYTHONIOENCODING=utf-8"
if not defined BIOLENS_PORT set "BIOLENS_PORT=8765"
set "URL_PORT=%BIOLENS_PORT%"
call :parseport %*

echo.
echo   ==========================================================
echo    BioLens  ^|  http://127.0.0.1:%URL_PORT%
echo   ==========================================================
echo    Interpreter : %PY%
echo    Browser opens automatically once the server is ready.
echo    Press Ctrl+C in this window to stop the server.
echo.

REM Poll the health endpoint, then open the default browser once it answers.
start "BioLens opener" /b powershell -NoProfile -WindowStyle Hidden -Command "for($i=0; $i -lt 45; $i++){ try { $r = Invoke-WebRequest -UseBasicParsing -Uri 'http://127.0.0.1:%URL_PORT%/api/health' -TimeoutSec 2; if($r.StatusCode -eq 200){ Start-Process 'http://127.0.0.1:%URL_PORT%/'; break } } catch {}; Start-Sleep -Seconds 1 }"

"%PY%" run.py %*
set "EXITCODE=%ERRORLEVEL%"
echo.
if not "%EXITCODE%"=="0" echo [BioLens] Server exited with code %EXITCODE%.
echo [BioLens] Stopped. Close this window or press any key to exit.
pause >nul
exit /b %EXITCODE%

:parseport
if "%~1"=="" goto :eof
if /i "%~1"=="--port" if not "%~2"=="" set "URL_PORT=%~2"
shift
goto :parseport

:bootstrap
echo [BioLens] No .venv found - first-time setup (uses system Python ONLY to create the venv).
where python >nul 2>&1
if errorlevel 1 (
  echo [BioLens] ERROR: Python is not on PATH. Install Python 3.11-3.13 and retry.
  pause
  exit /b 1
)
python -m venv .venv
if not exist "%PY%" goto setupfail
"%PY%" -m pip install --upgrade pip
"%PY%" -m pip install -r requirements.txt
if errorlevel 1 (
  echo [BioLens] Core install failed. Trying without Snakemake (direct engine fallback works).
  "%PY%" -m pip install numpy pandas scipy matplotlib seaborn statsmodels scikit-learn biopython Pillow PyYAML requests Jinja2 fastapi uvicorn python-multipart reportlab
)
if errorlevel 1 goto setupfail
echo [BioLens] Setup complete.
goto ready

:setupfail
echo [BioLens] ERROR: Setup failed. Read the pip output above, then retry.
pause
exit /b 1
