@echo off
cd /d "%~dp0"
title MARRVEL Variant Analyzer

echo ========================================
echo  MARRVEL Variant Analyzer
echo  Streamlit + Pydantic AI + MARRVEL API
echo ========================================
echo.
echo Installing dependencies (first run only)...
pip install -r requirements.txt -q
if %errorlevel% neq 0 (
    echo Warning: Some packages failed to install
    echo Continuing anyway...
)
echo.
echo Starting Streamlit...
echo Open http://localhost:8501 in your browser
echo Press Ctrl+C to stop
echo.
streamlit run app.py --server.port 8501
if %errorlevel% neq 0 (
    echo.
    echo To restart, double-click this file again.
    pause
)
