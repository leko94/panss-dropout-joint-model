@echo off
rem Starts the PANSS dynamic-prediction app on this computer and opens it in your browser.
rem Close this window to stop the app. The app and its bundle hold trial data: keep them on this computer.
setlocal
cd /d "%~dp0"
set "RS="
for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined RS set "RS=%%i"
if not defined RS for /d %%d in ("C:\Program Files\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS for /d %%d in ("%LOCALAPPDATA%\Programs\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS (echo Rscript was not found. Install R or run RUN_APP.R from RStudio. & pause & exit /b 1)
echo Starting the app (the first prediction takes about 10 seconds)...
"%RS%" --no-save --no-restore RUN_APP.R
pause
