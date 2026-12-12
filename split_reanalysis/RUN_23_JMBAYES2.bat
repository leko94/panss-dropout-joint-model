@echo off
rem Re-runs only the JMbayes2 fit (R/23_JMbayes2.R). Saved chains are reused.
setlocal
cd /d "%~dp0"
set "RS="
for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined RS set "RS=%%i"
if not defined RS for /d %%d in ("C:\Program Files\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS for /d %%d in ("%LOCALAPPDATA%\Programs\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
echo running > logs\RUNNING23.flag
start "keep awake" /min powershell -NoProfile -ExecutionPolicy Bypass -File keep_awake.ps1 -flag "%~dp0logs\RUNNING23.flag"
"%RS%" --no-save --no-restore R\run_one.R 23_JMbayes2.R
del logs\RUNNING23.flag
exit
