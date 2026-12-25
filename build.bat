@echo off
rem Builds flight.exe and tests.exe with Visual Studio 2022. No libraries are needed.
setlocal
set "VS="
for %%E in (Community Professional Enterprise BuildTools) do if exist "%ProgramFiles%\Microsoft Visual Studio\2022\%%E\VC\Auxiliary\Build\vcvars64.bat" if not defined VS set "VS=%ProgramFiles%\Microsoft Visual Studio\2022\%%E"
if not defined VS (echo Visual Studio 2022 with C++ was not found.& exit /b 1)
where cl >nul 2>nul || call "%VS%\VC\Auxiliary\Build\vcvars64.bat" >nul
cd /d "%~dp0"
if not exist build mkdir build
set FLAGS=/nologo /std:c++17 /O2 /fp:fast /arch:AVX2 /EHsc /W4 /MD /DNDEBUG /D_CRT_SECURE_NO_WARNINGS /DNOMINMAX /Fobuild\ 
cl %FLAGS% /MP /c src\scene.cpp src\film.cpp src\tracer.cpp src\reference.cpp src\main.cpp src\tests.cpp || exit /b 1
link /nologo /OUT:flight.exe build\scene.obj build\film.obj build\tracer.obj build\main.obj || exit /b 1
link /nologo /OUT:tests.exe build\scene.obj build\film.obj build\tracer.obj build\reference.obj build\tests.obj || exit /b 1
