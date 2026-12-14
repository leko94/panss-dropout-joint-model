@echo off
rem Stage 3a: CGI time structure and a short test of the package calls (300 patients).
rem About 15-30 minutes.
setlocal
cd /d "%~dp0"
set "RS="
for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined RS set "RS=%%i"
if not defined RS for /d %%d in ("C:\Program Files\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS for /d %%d in ("%LOCALAPPDATA%\Programs\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not exist logs mkdir logs
echo Using "%RS%"
"%RS%" --no-save --no-restore RUN_ALL.R stage3a > logs\RUN_STAGE3A_console.txt 2>&1
type logs\STATUS.txt
exit
