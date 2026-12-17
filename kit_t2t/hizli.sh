#!/usr/bin/env bash
# VisionC hızlı seviyeler (-1, -2) bütün insan genomunda: kitin hazırladığı HS.seq üzerinde sıkıştır + aç + karşılaştır,
# ardından büyük girdi için dizin ayarı denemeleri (yalnız sıkıştırma). Kitin kendi ikilisine ve işlerine dokunmaz;
# kod/visionc.c'yi ayrı bir ikili olarak derler. Windows'ta HIZLI_SEVIYELER.bat bunu çağırır.
# Kitin bir işi (VisionC ya da JARVIS3) koşarken çalışmaz: iki koşu birbirinin süresini bozar.
# Ortam: VC_IS=çalışma klasörü (varsayılan ~/visionc_t2t), VC_HIZLI_DENEME=0 ayar denemelerini atlar.
set -euo pipefail
KIT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ "${VC_YEREL:-0}" != 1 ]; then
    if ! grep -qi microsoft /proc/sys/kernel/osrelease 2>/dev/null || [ -n "${SSH_CONNECTION:-}${SSH_CLIENT:-}" ]; then
        echo "DURDU: burası bu bilgisayarın WSL'i değil gibi görünüyor (makine: $(hostname)). Bilerek çalıştırmak için: VC_YEREL=1"
        exit 1
    fi
fi
W="${VC_IS:-$HOME/visionc_t2t}"
SONUC="$KIT/sonuc"; CIKTI="$SONUC/T2T_HIZLI.txt"
KAYNAK="$KIT/../kod/visionc.c"
V="$W/bin/visionc_hizli"
[ -f "$W/HS.seq" ] || { echo "DURDU: $W/HS.seq yok. Önce HIZ_TESTI.bat ya da kitin bir işi veriyi hazırlamalı."; exit 1; }
[ -f "$KAYNAK" ] || { echo "DURDU: $KAYNAK yok."; exit 1; }
if pgrep -f "$W/bin/visionc " > /dev/null 2>&1 || pgrep -f "JARVIS3_2024" > /dev/null 2>&1; then
    echo "DURDU: kitin bir işi şu anda koşuyor. O bitince tekrar çalıştır (iki koşu birbirinin süresini bozar)."
    exit 1
fi
mkdir -p "$SONUC" "$W/hizli"
gcc -O3 -march=native -o "$V" "$KAYNAK" || { echo "DURDU: VisionC derlenemedi."; exit 1; }
cat > "$W/hizli/olc.py" <<'PY'
import resource, subprocess, sys, time
out = sys.argv[1]; cmd = sys.argv[2:]
t = time.time(); r = subprocess.call(cmd); dt = time.time() - t
ru = resource.getrusage(resource.RUSAGE_CHILDREN)
open(out, 'w').write(f"cikis={r} sure_s={dt:.1f} tepe_kb={ru.ru_maxrss}\n")
sys.exit(r)
PY
N=$(stat -c %s "$W/HS.seq")
yaz() { echo "$*" | tee -a "$CIKTI"; }
alan() { sed -n "s/.*$2=\([0-9.]*\).*/\1/p" "$1"; }
bpb() { python3 -c "print(f'{8 * $1 / $N:.4f}')"; }
{ echo "T2T (CHM13 v2.0) hızlı seviyeler — $(date '+%F %T')"; echo "Program: $("$V" 2>&1 | head -1) | dizi: $N baz | $(lscpu | sed -n 's/^Model name: *//p')"; echo; } > "$CIKTI"
cat "$CIKTI"
yaz "$(printf '%-44s %13s %8s %11s %9s %9s  %s' 'ayar' 'bayt' 'bit/baz' 'sıkıştırma' 'açma' 'tepe RAM' 'doğrulama')"
# kos <ad> <aç: 1/0> <seviye> [ORTAM=değer ...]
kos() {
    local ad=$1 ac=$2 sv=$3; shift 3
    local c="$W/hizli/c.txt" d="$W/hizli/d.txt" vc="$W/hizli/HS.vc" geri="$W/hizli/HS.geri" dog="-" sd="-"
    rm -f "$vc" "$geri"
    echo "[$(date '+%T')] $ad: sıkıştırma..."
    if ! env "$@" python3 "$W/hizli/olc.py" "$c" "$V" c "$sv" "$W/HS.seq" "$vc" 2> "$W/hizli/c.log" > /dev/null; then
        yaz "$(printf '%-44s %s' "$ad" "HATA (bkz. $W/hizli/c.log): $(tail -1 "$W/hizli/c.log")")"; return 0
    fi
    local b; b=$(stat -c %s "$vc")
    if [ "$ac" = 1 ]; then
        echo "[$(date '+%T')] $ad: açma..."
        if python3 "$W/hizli/olc.py" "$d" "$V" d "$vc" "$geri" 2> "$W/hizli/d.log" > /dev/null && cmp -s "$geri" "$W/HS.seq"; then dog=OK; else dog=FARKLI; fi
        sd="$(alan "$d" sure_s) s"
    fi
    yaz "$(printf '%-44s %13s %8s %11s %9s %9s  %s' "$ad" "$b" "$(bpb "$b")" "$(alan "$c" sure_s) s" "$sd" "$(python3 -c "print(f'{$(alan "$c" tepe_kb) / 1048576:.2f} GB')")" "$dog")"
    rm -f "$vc" "$geri"
}
kos "-1 (varsayılan)" 1 -1
kos "-2 (varsayılan: tohum 12, dizin 24 bit)" 1 -2
if [ "${VC_HIZLI_DENEME:-1}" = 1 ]; then
    yaz ""
    yaz "Büyük girdi için ayar denemeleri (yalnız sıkıştırma):"
    kos "-2 tohum 14, dizin 28 bit" 0 -2 DNACM_HRK=14 DNACM_HIB=28
    kos "-2 tohum 16, dizin 28 bit" 0 -2 DNACM_HRK=16 DNACM_HIB=28
    kos "-2 tohum 20, dizin 28 bit" 0 -2 DNACM_HRK=20 DNACM_HIB=28
    kos "-1 dereceler 1,12" 0 -1 DNACM_HCM=1,12
    kos "-2 dereceler 1,12 + tohum 16, dizin 28 bit" 0 -2 DNACM_HCM=1,12 DNACM_HRK=16 DNACM_HIB=28
fi
yaz ""
yaz "Karşılaştırma (yayımlanan, HumanGenome README): JARVIS3 Run56 539.129.963 bayt = 1,384 (641 dk, 13,7 GB);"
yaz "GeCo2 1,613 (18 dk); MFCompress 1,591-1,606 (11-22 dk); 2 bit = $(( (N + 3) / 4 )) bayt."
echo "Bitti: $CIKTI"
