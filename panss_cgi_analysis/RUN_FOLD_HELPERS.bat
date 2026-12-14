@echo off
rem Two extra workers for stage 3b: the J3 and J4 cross-validation fits in reverse fold order,
rem beside 32b_fit_J34 (which works forwards). Each waits until 32b has finished that model's full fit.
rem Logs: logs\32d_folds_J3.log and logs\32e_folds_J4.log. Stage 3b itself still finishes through RUN_STAGE3B.
cd /d "%~dp0"
set "RS="
for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined RS set "RS=%%i"
if not defined RS for /d %%d in ("C:\Program Files\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
if not defined RS for /d %%d in ("%LOCALAPPDATA%\Programs\R\R-*") do if exist "%%d\bin\Rscript.exe" set "RS=%%d\bin\Rscript.exe"
start "J3 fold helper" /min "%RS%" --no-save --no-restore R\run_one.R 32d_folds_J3.R
start "J4 fold helper" /min "%RS%" --no-save --no-restore R\run_one.R 32e_folds_J4.R
echo Two fold helpers started (J3, J4). This window can be closed.
timeout /t 5 >nul
exit
