@echo off
cd /d "%~dp0"
set "RETICULATE_PYTHON=%USERPROFILE%\.virtualenvs\silk-pycox-cpu\Scripts\python.exe"
"C:\Program Files\R\R-4.6.1\bin\Rscript.exe" repair.R "%~dp0..\..\..\review\sim_runs\%1"
