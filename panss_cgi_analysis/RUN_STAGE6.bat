@echo off
rem Stage 6 (post hoc, Addendum 5): mixture of dropout causes, tail of deteriorations, shrinkage.
rem Peuskens and the pooled external set. About 15-30 minutes.


rem The laptop is kept awake while it runs.
setlocal
cd /d "%~dp0"
set "RS="
for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined RS set "RS=%%i"
if not defined RS for /d %%d in ("C:\Program Files\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS for /d %%d in ("%LOCALAPPDATA%\Programs\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not exist logs mkdir logs
echo running > logs\RUNNING.flag
start "keep awake" /min powershell -NoProfile -ExecutionPolicy Bypass -File keep_awake.ps1 -flag "%~dp0logs\RUNNING.flag"
echo Stage 6 is running. Progress: logs\STATUS.txt and logs\RUN_ALL.log. Do not close this window.
"%RS%" --no-save --no-restore RUN_ALL.R stage6 > logs\RUN_STAGE6_console.txt 2>&1
del logs\RUNNING.flag
type logs\STATUS.txt
exit
