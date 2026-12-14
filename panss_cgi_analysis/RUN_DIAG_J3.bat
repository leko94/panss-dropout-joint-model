@echo off
rem Diagnostic for the J3 predict()/plug-in difference (writes logs\diag_J3.txt). Runs beside stage 3b.
cd /d "%~dp0"
set "RS="
for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined RS set "RS=%%i"
if not defined RS for /d %%d in ("C:\Program Files\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS for /d %%d in ("%LOCALAPPDATA%\Programs\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
start "J3 diagnostic" /min "%RS%" --no-save --no-restore R\run_one.R 35x_diag_J3.R
exit
