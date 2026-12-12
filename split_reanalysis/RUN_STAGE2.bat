@echo off
rem Stage 2 of the split-sample re-analysis: model selection, then the four joint
rem models (exact ML, JM, JMbayes2, INLAjoint) and the 20-draw sensitivity run in
rem parallel, then the comparison tables and plots. Several hours. Resumable:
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
echo Stage 2 is running. Progress: logs\STATUS.txt and logs\RUN_ALL.log. Do not close this window.
"%RS%" --no-save --no-restore RUN_ALL.R stage2 > logs\RUN_STAGE2_console.txt 2>&1
del logs\RUNNING.flag
type logs\STATUS.txt
exit
