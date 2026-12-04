@echo off
rem  Runs the whole refit. Double-click this file, or run it from a command prompt.
rem  Uses the first Rscript on the PATH, otherwise the newest R in Program Files.
rem  If your packages are installed in a different R, run RUN_ALL.R from RStudio instead.
setlocal
cd /d "%~dp0"
set "RS="
for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined RS set "RS=%%i"
if not defined RS for /d %%d in ("C:\Program Files\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS for /d %%d in ("%LOCALAPPDATA%\Programs\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS (
  echo Could not find Rscript.exe. Open RStudio and run:
  echo   source^("%~dp0RUN_ALL.R"^)
  pause
  exit /b 1
)
echo Using "%RS%"
"%RS%" --no-save --no-restore "%~dp0RUN_ALL.R" %*
echo.
echo Finished. The summary is in logs\RUN_ALL.log
pause
