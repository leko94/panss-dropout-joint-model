@echo off
rem  Starts the app and saves screenshots of its tabs into the screenshots folder.
rem  Double-click this file. Close the window afterwards to stop the app.
setlocal
cd /d "%~dp0"
set "RS="
for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined RS set "RS=%%i"
if not defined RS for /d %%d in ("C:\Program Files\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS for /d %%d in ("%LOCALAPPDATA%\Programs\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS (
  echo Could not find Rscript.exe.
  pause
  exit /b 1
)
echo Using "%RS%"
"%RS%" --no-save --no-restore "%~dp0SNAP_APP.R"
pause
