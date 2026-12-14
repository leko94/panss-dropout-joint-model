@echo off
rem J3 check: analytic baseline shift for all fits and synthetic-patient calibration (logs\sim_check.txt). About 30-60 min.
cd /d "%~dp0"
set "RS="
for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined RS set "RS=%%i"
if not defined RS for /d %%d in ("C:\Program Files\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS for /d %%d in ("%LOCALAPPDATA%\Programs\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
start "J3 simulation check" /min "%RS%" --no-save --no-restore R\run_one.R 35z_sim_check.R
exit
