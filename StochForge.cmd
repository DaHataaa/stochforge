@echo off
setlocal
cd /d "%~dp0"
set PYTHONPATH=%~dp0
set PORT=0
if not "%~1"=="" set PORT=%~1
python -m stochforge.lab desktop --host 127.0.0.1 --port %PORT%
