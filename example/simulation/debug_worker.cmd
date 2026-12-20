@echo off
cd /d "%~dp0"
"C:\Program Files\R\R-4.6.1\bin\Rscript.exe" run_tasks.R "%~dp0..\..\..\review\sim_runs\pilotT.rds" "%~dp0..\..\..\review\sim_runs\pilot" 0 2000
