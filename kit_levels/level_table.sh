#!/usr/bin/env bash
# VisionC seviye tablosu kiti: bütün veri setlerinde seviye 0-5 (sıkıştır + aç + özgün diziyle karşılaştır), süre ve tepe bellek.
# Windows'ta LEVEL_TABLE.bat ile başlatılır (WSL2 Ubuntu). Kesilirse yeniden başlatın: biten ölçümler atlanır.
#
# Veri: src/download_data.sh (sabit commit'ler, sha256 doğrulamalı), src/download_extra_data.sh (sinek dm6, DNAcorpus),
#       T2T (kit_t2t'nin ~/visionc_t2t/HS.seq'i varsa o, yoksa indirilir; ön işleme T2T kitiyle aynı).
# Ortam: VC_TABLO_IS=çalışma klasörü (varsayılan ~/visionc_tablo), VC_SEVIYE="0 1 2 3 4 5", VC_APT=0 paket kurulumunu atlar,
#        VC_T2T=0 bütün genomu atlar, VC_BELLEK=0 bellek ızgarasını atlar, VC_VERI="mito ecoli" yalnız bu veriler (deneme),
#        VC_T2T_M="13700000000": bütün genomu her seviyede bu -M bütçe(ler)iyle de ölçer (düz ölçümden önce),
#        VC_T2T_HKT="26,28,28": bütün genomu her seviyede bu tablo boylarıyla da ölçer (-H 26 -K 28 -T 28; deneme),
#        VC_ACMA=0: yalnız sıkıştır (açma ve karşılaştırma yok; deneme ölçümleri için, satırda ACILMADI yazar),
#        VC_YEREL=1 WSL dışında çalıştırmaya izin verir.
set -uo pipefail

KITSURUM=3    # 1: VisionC 0.15.2 (seviyeler 0-7), seviye 0-5; 2: VisionC 0.16 (seviyeler 0-5, hepsi), 33 veri + bellek ızgarası; 3: VisionC 0.18 (ızgara seviye 4-5)
KIT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJE="$(cd "$KIT/.." && pwd)"
if [ "${VC_YEREL:-0}" != 1 ]; then
    if ! grep -qi microsoft /proc/sys/kernel/osrelease 2>/dev/null || [ -n "${SSH_CONNECTION:-}${SSH_CLIENT:-}" ]; then
        echo "DURDU: burası bu bilgisayarın WSL'i değil gibi görünüyor ($(hostname), $(uname -r)). Bilerek: VC_YEREL=1 bash level_table.sh"
        exit 1
    fi
fi
W="${VC_TABLO_IS:-$HOME/visionc_tablo}"
SONUC="$KIT/results"
mkdir -p "$W/bin" "$W/is" "$SONUC"
SEVIYELER="${VC_SEVIYE:-0 1 2 3 4 5}"
V="$W/bin/visionc"
SRM=$(sed -n 's/^#define SURUM "\(.*\)".*/\1/p' "$KIT/visionc.c")   # ölçüm işaretleri sürüme bağlı: seviye numaraları sürümden sürüme değişebilir
T2T_URL=https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz
CSV="$SONUC/level_table.csv"

log() { echo "[$(date '+%F %T')] $*" | tee -a "$W/log.txt"; cp -f "$W/log.txt" "$SONUC/log.txt" 2>/dev/null || true; }
hata() { log "HATA: $*"; exit 1; }
bitti() { [ -f "$W/.bitti_$1" ]; }
isaretle() { touch "$W/.bitti_$1"; }

echo "Çalıştığı yer: $(hostname) · $(nproc) çekirdek · $(free -g | awk '/^Mem:/{print $2}') GB bellek (WSL sınırı) · iş klasörü $W"

# süre + tepe bellek (/usr/bin/time gerekmez): olc cikti.txt komut...
cat > "$W/olc.py" <<'EOF'
import os, subprocess, sys, time
out = sys.argv[1]; cmd = sys.argv[2:]
t = time.time(); p = subprocess.Popen(cmd, stdout=subprocess.DEVNULL); _, st, ru = os.wait4(p.pid, 0); dt = time.time() - t
r = os.WEXITSTATUS(st) if os.WIFEXITED(st) else -1
open(out, 'w').write(f"cikis={r} sure_s={dt:.2f} tepe_kb={ru.ru_maxrss}\n")
sys.exit(0 if r == 0 else 1)
EOF
olc() { local out=$1; shift; python3 "$W/olc.py" "$out" "$@"; }
deger() { sed -n "s/.*$2=\([0-9.]*\).*/\1/p" "$1"; }

adim_kur() {
    local surum; surum=$(sed -n 's/^#define SURUM "\(.*\)".*/\1/p' "$KIT/visionc.c")
    local var=""; [ -x "$V" ] && var=$("$V" 2>&1 | head -1)      # (boru hattının çıkış koduna bakılmaz: kullanım metni 1 döner)
    if bitti kur && [ "${var#VisionC $surum }" != "$var" ]; then return 0; fi
    local eksik=""
    for k in gcc git curl unzip python3 seqtk wget; do command -v "$k" > /dev/null 2>&1 || eksik="$eksik $k"; done
    if [ "${VC_APT:-1}" = 1 ] && [ -n "$eksik" ]; then
        log "kur: Ubuntu paketleri kuruluyor (eksik:$eksik; sudo şifren istenebilir)"
        sudo apt-get update -qq || hata "apt-get update"
        sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -qq build-essential git curl unzip python3 seqtk wget > /dev/null || hata "paket kurulumu"
    fi
    log "kur: VisionC $surum derleniyor"
    gcc -O3 -march=native -o "$V" "$KIT/visionc.c" -lm 2> "$W/derle.log" || gcc -O2 -o "$V" "$KIT/visionc.c" -lm 2>> "$W/derle.log" ||
        hata "VisionC derlenemedi (bkz. $W/derle.log)"
    { echo "tarih: $(date '+%F %T')"; echo "VisionC: $("$V" 2>&1 | head -1)"; echo "kaynak sha256: $(sha256sum "$KIT/visionc.c" | cut -d' ' -f1)";
      echo "gcc: $(gcc --version | head -1)"; echo "cekirdek: $(uname -r)"; lscpu | grep -E 'Model name|^CPU\(s\)' || true; free -g | head -2; } > "$SONUC/machine.txt"
    isaretle kur
}

adim_veri() {
    if bitti veri; then return 0; fi
    log "veri: geliştirme ve dış veriler (src/download_data.sh: sabit commit'ler, sha256 doğrulamalı)"
    bash "$PROJE/src/download_data.sh" "$W/veri" > "$W/veri_indir.log" 2>&1 || hata "download_data.sh (bkz. $W/veri_indir.log)"
    log "veri: sinek genomu ve DNAcorpus (src/download_extra_data.sh)"
    bash "$PROJE/src/download_extra_data.sh" "$W/veri_ek" > "$W/veri_ek.log" 2>&1 || hata "download_extra_data.sh (bkz. $W/veri_ek.log)"
    cp -f "$W/veri_ek/KAYNAK.txt" "$SONUC/extra_data_source.txt"
    log "veri: ACGT akışlarına çevirme (src/prep.py)"
    python3 -I "$PROJE/src/prep.py" "$W/veri_ek/dm6.fa.gz" "$W/veri/sinek_dm6.seq" > /dev/null || hata "dm6 ön işleme"
    rm -rf "$W/veri_ek/derlem"; mkdir -p "$W/veri_ek/derlem"
    unzip -q -o "$W/veri_ek/DNACorpus.zip" -d "$W/veri_ek/derlem" || hata "DNACorpus.zip açılamadı"
    local say=0
    while IFS= read -r f; do
        local ad; ad=$(basename "$f" | tr -c 'A-Za-z0-9_\n' '_')
        python3 -I "$PROJE/src/prep.py" "$f" "$W/veri/derlem_$ad.seq" > /dev/null || hata "DNAcorpus $ad ön işleme"
        [ -s "$W/veri/derlem_$ad.seq" ] || rm -f "$W/veri/derlem_$ad.seq"
        say=$((say + 1))
    done < <(find "$W/veri_ek/derlem" -type f -size +1k ! -iname '*.txt' ! -iname '*.md' ! -iname '*.pdf' ! -iname 'readme*' ! -iname 'license*' ! -name '.*' | sort)
    log "veri: DNAcorpus $say dosya"
    { echo "# ACGT akışları (baz sayısı, sha256)"; for f in "$W"/veri/*.seq; do echo "$(basename "$f") $(stat -L -c %s "$f") $(sha256sum "$f" | cut -d' ' -f1)"; done; } > "$SONUC/data.txt"
    isaretle veri
}

adim_t2t() {
    if bitti t2t; then return 0; fi
    local hs="$HOME/visionc_t2t/HS.seq"
    if [ -s "$hs" ] && [ "$(stat -c %s "$hs")" = 3117292120 ]; then
        ln -sf "$hs" "$W/veri/t2t.seq"; log "veri: T2T, T2T kitinin HS.seq'i kullanılıyor (3.117.292.120 baz)"
    else
        log "veri: T2T indiriliyor (yaklaşık 1 GB) ve ön işleniyor (T2T kitiyle aynı: seqtk seq -U | tr -d -c ACGT)"
        wget -c -q -O "$W/chm13v2.0.fa.gz" "$T2T_URL" || hata "T2T indirme"
        seqtk seq -U "$W/chm13v2.0.fa.gz" | tr -d -c "ACGT" > "$W/veri/t2t.seq" || hata "T2T ön işleme"
        [ "$(stat -L -c %s "$W/veri/t2t.seq")" = 3117292120 ] || hata "T2T baz sayısı beklenenden farklı"
    fi
    isaretle t2t
}

# tek ölçüm: kos <veri> <seviye> <etiket> [ek seçenekler...]
kos() {
    local ad=$1 sv=$2 et=$3; shift 3
    local isim="${ad}__${et}"; [ "$SRM" = 0.15.2 ] || isim="v${SRM}_$isim"
    if bitti "o_$isim"; then return 0; fi                    # tam ölçüm (açmalı) varsa her durumda atlanır
    [ "${VC_ACMA:-1}" = 0 ] && isim="${isim}_yalnizc"       # yalnız sıkıştırma: ayrı işaret (sonra tam ölçüm yapılabilsin)
    if bitti "o_$isim"; then return 0; fi
    local g="$W/veri/$ad.seq" c="$W/is/$isim.vc" r="$W/is/$isim.geri"
    printf '%s · %s · %s · başladı %s\n' "$ad" "-$sv $*" "$((SIRA))/$TOPLAM" "$(date '+%H:%M')" > "$SONUC/PROGRESS.txt"
    local dc=ok
    olc "$W/is/$isim.c.txt" "$V" c -q -"$sv" "$@" "$g" "$c" 2> "$W/is/$isim.c.log" || dc="sikistirma_hatasi"
    local bayt=- acs=- ackb=- dog=-
    if [ "$dc" = ok ] && [ "${VC_ACMA:-1}" = 0 ]; then
        bayt=$(stat -c %s "$c"); dog=ACILMADI
    elif [ "$dc" = ok ]; then
        bayt=$(stat -c %s "$c")
        if olc "$W/is/$isim.d.txt" "$V" d -q "$c" "$r" 2> "$W/is/$isim.d.log"; then
            if cmp -s "$r" "$g"; then dog=OK; else dog=FARKLI; fi
            acs=$(deger "$W/is/$isim.d.txt" sure_s); ackb=$(deger "$W/is/$isim.d.txt" tepe_kb)
        else dog=ACMA_HATASI; fi
    else
        grep -qE "budget too small|butce yetmez" "$W/is/$isim.c.log" 2>/dev/null && dc="butce_yetmez"
        dog="$dc"
    fi
    rm -f "$c" "$r"
    local n; n=$(stat -L -c %s "$g")        # -L: t2t.seq bir kısayol (kısayolun kendi boyu değil, hedefin)
    local bpb=-; [ "$bayt" != - ] && bpb=$(python3 -c "print(f'{8*$bayt/$n:.4f}')")
    [ -f "$CSV" ] || echo "veri,baz,seviye,secenek,bayt,bit_baz,sikistirma_s,acma_s,sikistirma_kb,acma_kb,dogrulama,surum" > "$CSV"
    echo "$ad,$n,-$sv,\"$*\",$bayt,$bpb,$(deger "$W/is/$isim.c.txt" sure_s),$acs,$(deger "$W/is/$isim.c.txt" tepe_kb),$ackb,$dog,$("$V" 2>&1 | head -1 | awk '{print $2}')" >> "$CSV"
    log "$ad -$sv $*: $bayt bayt ($bpb bit/baz), sıkıştırma $(deger "$W/is/$isim.c.txt" sure_s) s, açma $acs s, $dog"
    isaretle "o_$isim"
}

adim_olc() {
    # küçükten büyüğe; geliştirme dilimleri (chr21_5M, chr20_8M, chr21_1M_rnd) tabloda yok
    local liste=(mito sarscov2 plazmit_pUTI89 maya_chrI portiera h_influenzae ecoli b_fragilis kivi_chr1)
    local d; for d in $(cd "$W/veri" && ls derlem_*.seq 2>/dev/null | sed 's/\.seq$//' | while read -r x; do echo "$(stat -c %s "$W/veri/$x.seq") $x"; done | sort -n | awk '{print $2}'); do liste+=("$d"); done
    liste+=(insan_chr22 chr21 mm_chr19 chr20 sinek_dm6)
    [ "${VC_T2T:-1}" = 1 ] && liste+=(t2t)
    [ -n "${VC_VERI:-}" ] && read -r -a liste <<< "$VC_VERI"     # deneme: yalnız bu veriler
    local izgara=() m
    if [ "${VC_BELLEK:-1}" = 1 ]; then for m in 1G 2G 4G; do izgara+=("$m"); done; fi
    local genom_m=(); read -r -a genom_m <<< "${VC_T2T_M:-}"
    local nsv; nsv=$(echo $SEVIYELER | wc -w); local t2t_var=0
    for ad in "${liste[@]}"; do [ "$ad" = t2t ] && t2t_var=1; done
    local hkt=(); [ -n "${VC_T2T_HKT:-}" ] && IFS=, read -r -a hkt <<< "$VC_T2T_HKT"
    [ ${#hkt[@]} = 0 ] || [ ${#hkt[@]} = 3 ] || { log "VC_T2T_HKT üç sayı olmalı (H,K,T): $VC_T2T_HKT"; exit 1; }
    local nhkt=0; [ ${#hkt[@]} = 3 ] && nhkt=1
    TOPLAM=$(( ${#liste[@]} * nsv + ${#izgara[@]} * 2 + t2t_var * (${#genom_m[@]} + nhkt) * nsv )); SIRA=0
    local ad sv
    for ad in "${liste[@]}"; do
        [ -s "$W/veri/$ad.seq" ] || { log "UYARI: $ad.seq yok, geçildi"; continue; }
        if [ "$ad" = t2t ]; then                   # bütün genom, verilen bütçeyle (JARVIS3 ile aynı bellek sınıfı); önce bu
            for m in "${genom_m[@]}"; do for sv in $SEVIYELER; do SIRA=$((SIRA + 1)); kos t2t "$sv" "s${sv}_M$m" -M "$m"; done; done
            if [ $nhkt = 1 ]; then for sv in $SEVIYELER; do SIRA=$((SIRA + 1))
                kos t2t "$sv" "s${sv}_H${hkt[0]}K${hkt[1]}T${hkt[2]}" -H "${hkt[0]}" -K "${hkt[1]}" -T "${hkt[2]}"; done; fi
        fi
        for sv in $SEVIYELER; do SIRA=$((SIRA + 1)); kos "$ad" "$sv" "s$sv"; done
        if [ "$ad" = chr21 ]; then                 # bellek ızgarası: ana modelin seviyeleri (4, 5), -M ile (seçim tablosu)
            for m in "${izgara[@]}"; do for sv in 4 5; do SIRA=$((SIRA + 1)); kos chr21 "$sv" "s${sv}_M$m" -M "$m"; done; done
        fi
    done
}

rapor() {
    [ -f "$CSV" ] || return 0
    python3 - "$CSV" "$SONUC/LEVEL_TABLE.txt" "$SONUC/machine.txt" "$SRM" <<'EOF'
import csv, sys
rows = [r for r in csv.DictReader(open(sys.argv[1])) if r['surum'] == sys.argv[4]]   # yalnız bu sürümün satırları (csv hepsini tutar)
mak = open(sys.argv[3]).read().strip().splitlines() if sys.argv[3] else []
L = [f"VisionC {sys.argv[4]} seviye tablosu (her satır: sıkıştır + aç + özgün diziyle karşılaştır)", ""] + ["  " + m for m in mak] + [""]
veriler = []
for r in rows:
    if r['veri'] not in veriler: veriler.append(r['veri'])
for v in veriler:
    rr = [r for r in rows if r['veri'] == v]
    baz = max(int(r['baz']) for r in rr)       # kitin ilk sürümü T2T'de kısayolun boyunu (27) yazmıştı: en büyüğü doğru olan
    L.append(f"{v} ({baz:,} baz)".replace(',', '.'))
    for r in rr:
        if r['bayt'].isdigit(): r['bit_baz'] = f"{8 * int(r['bayt']) / baz:.4f}"
        se = (r['seviye'] + ' ' + r['secenek']).strip()
        kb = r['sikistirma_kb']; mb = f"{int(kb)/1024:7.0f} MB" if kb not in ('', '-') else '      -'
        L.append(f"  {se:18s} {r['bayt']:>13s} bayt  {r['bit_baz']:>7s} bit/baz  sık {r['sikistirma_s']:>8s} s  aç {r['acma_s']:>8s} s  {mb}  {r['dogrulama']}")
    L.append("")
open(sys.argv[2], 'w').write("\n".join(L) + "\n")
EOF
}

adim_kur
adim_veri
[ "${VC_T2T:-1}" = 1 ] && adim_t2t
log "ölçüm başladı (seviyeler: $SEVIYELER)"
adim_olc
rapor
log "HEPSİ BİTTİ: sonuçlar $SONUC/LEVEL_TABLE.txt ve level_table.csv"
echo "bitti" > "$SONUC/PROGRESS.txt"
