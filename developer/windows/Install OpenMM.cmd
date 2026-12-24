@echo off
setlocal
cd /d "%~dp0" || exit /b 1
echo Close Studio before installing. This optional step adds OpenMM 8.6.1 to this folder.
echo It uses the official PyPI wheel beside this script or downloads it from files.pythonhosted.org.
echo Only the verified Windows x64 wheel will be extracted. No system settings will change.
choice /C YN /M "Install the local OpenMM add-on"
if not "%errorlevel%"=="1" exit /b 0
"runtime\python.exe" -I -B -X utf8 "runtime\install_openmm.py"
set "result=%errorlevel%"
pause
exit /b %result%
