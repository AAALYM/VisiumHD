@echo off
REM Launcher for the seurat6 R environment.
REM Why this exists: conda's R on Windows exits with STATUS_DLL_NOT_FOUND (0xC0000135)
REM unless the environment's DLL directories are on PATH, and it needs a writable TMP.
setlocal
set "ENV=C:\VisiumHD\r\envs\seurat6"
set "PATH=%ENV%;%ENV%\lib\R\bin\x64;%ENV%\Library\bin;%ENV%\Library\usr\bin;%ENV%\Scripts;%PATH%"
set "R_HOME=%ENV%\lib\R"
set "TMP=%ENV%\tmp"
set "TEMP=%ENV%\tmp"
set "R_USER=%ENV%\tmp"
if not exist "%TMP%" mkdir "%TMP%" >nul 2>&1
"%ENV%\lib\R\bin\x64\Rscript.exe" %*
endlocal
