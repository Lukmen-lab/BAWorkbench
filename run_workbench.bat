@echo off
setlocal EnableExtensions

pushd "%~dp0" || exit /b 1
set "ENV_NAME=ba_conjugate_workbench"

set "WORKBENCH_PYTHON="
if /I "%CONDA_DEFAULT_ENV%"=="%ENV_NAME%" if exist "%CONDA_PREFIX%\python.exe" set "WORKBENCH_PYTHON=%CONDA_PREFIX%\python.exe"
for %%I in ("%LOCALAPPDATA%\miniforge3" "%USERPROFILE%\miniforge3") do (
    if not defined WORKBENCH_PYTHON if exist "%%~I\envs\%ENV_NAME%\python.exe" set "WORKBENCH_PYTHON=%%~I\envs\%ENV_NAME%\python.exe"
)
if defined WORKBENCH_PYTHON goto run_python

where mamba >nul 2>nul
if not errorlevel 1 goto run_mamba

set "CONDA_LAUNCHER="
where conda >nul 2>nul
if not errorlevel 1 set "CONDA_LAUNCHER=conda"
if not defined CONDA_LAUNCHER if exist "%LOCALAPPDATA%\miniforge3\condabin\conda.bat" set "CONDA_LAUNCHER=%LOCALAPPDATA%\miniforge3\condabin\conda.bat"
if not defined CONDA_LAUNCHER if exist "%USERPROFILE%\miniforge3\condabin\conda.bat" set "CONDA_LAUNCHER=%USERPROFILE%\miniforge3\condabin\conda.bat"
if not defined CONDA_LAUNCHER goto missing_environment_manager

call "%CONDA_LAUNCHER%" run --no-capture-output -n "%ENV_NAME%" python -m ba_conjugate_workbench.launcher
goto finished

:run_python
for %%I in ("%WORKBENCH_PYTHON%") do set "PATH=%%~dpI;%%~dpILibrary\bin;%%~dpIScripts;%PATH%"
"%WORKBENCH_PYTHON%" -m ba_conjugate_workbench.launcher
goto finished

:run_mamba
call mamba run -n "%ENV_NAME%" python -m ba_conjugate_workbench.launcher
goto finished

:missing_environment_manager
echo Neither mamba nor conda was found. Run this launcher from a Miniforge prompt.
popd
exit /b 1

:finished
set "STATUS=%ERRORLEVEL%"
popd
exit /b %STATUS%
