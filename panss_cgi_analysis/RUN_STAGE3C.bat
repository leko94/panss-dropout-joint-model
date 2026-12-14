@echo off
rem Stage 3b of the PANSS + CGI analysis: landmark models, then the JMbayes2 fits
rem (J1, J2 and J3, J4 in two processes) and INLAjoint (I1, I3), all Peuskens and 5 folds, in
rem parallel; then predictions and internal performance. Many hours. Resumable:
rem double-click again after a stop and it carries on from the saved fits.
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
echo Stage 3c (predictions and internal performance) is running. Progress: logs\STATUS.txt and logs\RUN_ALL.log. Do not close this window.
"%RS%" --no-save --no-restore RUN_ALL.R stage3c > logs\RUN_STAGE3C_console.txt 2>&1
del logs\RUNNING.flag
type logs\STATUS.txt
exit
