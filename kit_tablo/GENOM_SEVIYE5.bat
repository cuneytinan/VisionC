@echo off
setlocal
chcp 65001 >nul
title VisionC butun genom, seviye 5
cd /d "%~dp0"
set "D="
for %%d in (Ubuntu Ubuntu-24.04 Ubuntu-22.04 Ubuntu-20.04) do (
  if not defined D (
    wsl -d %%d -e true >nul 2>&1 && set "D=%%d"
  )
)
if not defined D goto wslyok
echo Dagitim: %D%
echo Butun insan genomu (T2T), seviye 5 (en iyi oran), iki olcum:
echo   1) -M 13700000000 (13,7 GB butce; 0.16'da -5'in kendiliginden sectigi duzen): yaklasik 12 saat
echo   2) -M'siz (0.16: ayni duzen; ayni dosya cikmali): yaklasik 12 saat
echo Her olcum: sikistir + ac + ozgun diziyle karsilastir. WSL'de ~13 GB bellek kullanir.
echo Bu pencereyi KAPATMAYIN, bilgisayar uykuya gecmesin (sarjda, uyku kapali).
echo Ilerleme: %~dp0sonuc\ILERLEME.txt   Sonuc: %~dp0sonuc\SEVIYE_TABLOSU.txt
wsl -d %D% --cd "%~dp0." env VC_VERI=t2t VC_SEVIYE=5 VC_BELLEK=0 VC_T2T_M=13700000000 bash tablo.sh
echo.
echo Betik bitti ya da durdu. Tekrar calistirirsaniz biten olcumleri atlar.
pause
exit /b

:wslyok
echo WSL2 Ubuntu bulunamadi. Once kit_t2t\BASLAT.bat ile WSL kurulumunu yapin.
pause
