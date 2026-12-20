@echo off
cd /d "%~dp0"
"C:\Program Files\R\R-4.6.1\bin\Rscript.exe" launch.R "%~dp0..\..\..\review\sim_runs\pilotT.rds" "%~dp0..\..\..\review\sim_runs\pilot" 12
