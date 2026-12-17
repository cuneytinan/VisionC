@echo off
setlocal
chcp 65001 >nul
title VisionC seviye tablosu
cd /d "%~dp0"
set "D="
for %%d in (Ubuntu Ubuntu-24.04 Ubuntu-22.04 Ubuntu-20.04) do (
  if not defined D (
    wsl -d %%d -e true >nul 2>&1 && set "D=%%d"
  )
)
if not defined D goto wslyok
echo Dagitim: %D%
echo Bu pencereyi KAPATMAYIN, bilgisayar uykuya gecmesin (sarjda, uyku kapali).
echo Sure: yaklasik 15-20 saat. Ilerleme: %~dp0sonuc\ILERLEME.txt
echo Sonuc: %~dp0sonuc\SEVIYE_TABLOSU.txt
wsl -d %D% --cd "%~dp0." bash tablo.sh
echo.
echo Betik bitti ya da durdu. Tekrar calistirirsaniz biten olcumleri atlar.
pause
exit /b

:wslyok
echo WSL2 Ubuntu bulunamadi. Once kit_t2t\BASLAT.bat ile WSL kurulumunu yapin.
pause
