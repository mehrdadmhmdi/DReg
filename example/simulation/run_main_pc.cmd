@echo off
cd /d "%~dp0"
set R="C:\Program Files\R\R-4.6.1\bin\Rscript.exe"
set OUT=%~dp0..\..\..\review\sim_runs
%R% make_tasks.R table %1 %2 %3 %4 "%OUT%\main_n%1_k%2_pc.rds"
%R% launch.R "%OUT%\main_n%1_k%2_pc.rds" "%OUT%\main_n%1_k%2" %5
