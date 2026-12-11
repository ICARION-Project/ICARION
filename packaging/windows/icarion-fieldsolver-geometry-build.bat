REM ICARION: Ion Collision And Reaction IntegratiON
REM SPDX-License-Identifier: GPL-3.0-only
REM Copyright (c) 2026 Christoph Schaefer
@echo off
setlocal
set SCRIPT_DIR=%~dp0
python "%SCRIPT_DIR%..\share\icarion\tools\fieldsolver_geometry_build.py" %*
