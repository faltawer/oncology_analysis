@echo off
REM Activate the Conda environment
call conda activate oncology2

REM Start the Streamlit app
streamlit run ".\comparison_unittest_dashboard.py"
