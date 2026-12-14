@echo off
rem Writes JMbayes2 code and fit structure to logs\jmb_internals.txt (diagnostic).
cd /d "%~dp0"
set "RS="
for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined RS set "RS=%%i"
if not defined RS for /d %%d in ("C:\Program Files\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS for /d %%d in ("%LOCALAPPDATA%\Programs\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
start "JMbayes2 internals" /min "%RS%" --no-save --no-restore R\run_one.R 35y_jmb_internals.R
exit
