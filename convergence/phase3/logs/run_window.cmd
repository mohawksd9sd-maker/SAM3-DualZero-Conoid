@echo off
set OMP_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
set MKL_NUM_THREADS=1
cd /d "<STARK-work-folder>\src\stark"
"<STARK-work-folder>\venv\Scripts\python.exe" -u window_roots.py 18 > "<STARK-work-folder>\logs\window.log" 2>&1
echo EXIT %ERRORLEVEL% >> "<STARK-work-folder>\logs\window.log"
