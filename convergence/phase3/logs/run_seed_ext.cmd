@echo off
set OMP_NUM_THREADS=2
set OPENBLAS_NUM_THREADS=2
set MKL_NUM_THREADS=2
cd /d "<STARK-work-folder>\src\stark"
"<STARK-work-folder>\venv\Scripts\python.exe" -u seed_ext.py > "<STARK-work-folder>\logs\seed_ext.log" 2>&1
echo EXIT %ERRORLEVEL% >> "<STARK-work-folder>\logs\seed_ext.log"
