@echo off
setlocal
chcp 65001 >nul
title VisionC T2T hizli seviyeler
cd /d "%~dp0"
rem VisionC hizli seviyeleri (-1, -2) butun insan genomunda olcer: results\T2T_HIZLI.txt (yaklasik 30-45 dk).
rem Kitin bir isi (1_..4_ ya da START) kosarken calismaz; o is bitince calistirin.
set "D="
for %%d in (Ubuntu Ubuntu-24.04 Ubuntu-22.04 Ubuntu-20.04) do (
  if not defined D (
    wsl -d %%d -e true >nul 2>&1 && set "D=%%d"
  )
)
if not defined D (
  echo WSL2 Ubuntu bulunamadi. Once SPEED_TEST.bat ya da START.bat calistirin.
  pause
  exit /b 1
)
echo Bu pencereyi KAPATMAYIN. Sonuc: %~dp0results\T2T_HIZLI.txt
wsl -d %D% --cd "%~dp0." bash fast_levels.sh
echo.
pause
