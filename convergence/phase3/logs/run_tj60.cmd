@echo off
set OMP_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
set MKL_NUM_THREADS=1
cd /d "<STARK-work-folder>\src\sam3-convergence\engine"
"<STARK-work-folder>\venv\Scripts\python.exe" -u tj_norms.py 60 > "<STARK-work-folder>\logs\tj60.log" 2>&1
echo EXIT %ERRORLEVEL% >> "<STARK-work-folder>\logs\tj60.log"
