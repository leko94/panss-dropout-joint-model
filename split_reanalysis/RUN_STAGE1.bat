@echo off
rem Stage 1 of the split-sample re-analysis: rebuild the data, draw the dropout
rem times, split the trial, record package versions. About one minute.
setlocal
cd /d "%~dp0"
set "RS="
for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined RS set "RS=%%i"
if not defined RS for /d %%d in ("C:\Program Files\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS for /d %%d in ("%LOCALAPPDATA%\Programs\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not exist logs mkdir logs
echo Using "%RS%"
"%RS%" --no-save --no-restore RUN_ALL.R stage1 > logs\RUN_STAGE1_console.txt 2>&1
type logs\STATUS.txt
exit
