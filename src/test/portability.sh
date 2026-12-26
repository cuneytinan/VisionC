#!/bin/bash
# VisionC taşınabilirlik ve sağlamlık testi (her sürümden önce "HEPSI TAMAM" demeli).
# 1) Her derleyici / bayrak / mimari varyantıyla aynı girdileri sıkıştırır; bütün .vc dosyaları referansla (gcc -O2)
#    bayt bayt aynı olmalı ve her varyant referans dosyaları doğru açmalı.
# 2) Sağlamlık: temizleyicili (UBSan+ASan) derlemeyle bulanık test (rastgele FASTA/ikili gidiş-dönüş + bozulmuş .vc).
# Kullanım: portability.sh visionc.c girdi_klasoru [is_klasoru]   (girdiler: make_inputs.py)
# Gerekli (yoksa o varyant atlanır): gcc, clang, aarch64/s390x/i686/arm-linux-gnueabihf çapraz gcc, qemu-user, python3.
# gcc_ubsan_asan_avx2 (0.19'dan beri): ana modelin AVX2 yolunu temizleyicilerle koşar; AVX2'li 64 bit x86 işlemci ister.
set -u
SRC=$(readlink -f "$1"); GD=$(readlink -f "$2"); W=${3:-/tmp/vc_tasinabilirlik}
BURASI=$(dirname "$(readlink -f "$0")")
rm -rf "$W"; mkdir -p "$W/bin" "$W/out"
VARYANT=(
"gcc_O0|gcc|-O0|"
"gcc_O2|gcc|-O2|"
"gcc_O3_native|gcc|-O3 -march=native|"
"gcc_Os|gcc|-Os|"
"gcc_O3_native_fastmath|gcc|-O3 -march=native -ffast-math -funroll-loops|"
"clang_O2|clang|-O2|"
"clang_O3_native_fastmath|clang|-O3 -march=native -ffast-math|"
"gcc_ubsan_asan|gcc|-O1 -g -fsanitize=undefined,address -fno-sanitize-recover=all|"
"gcc_ubsan_asan_avx2|gcc|-O1 -g -mavx2 -fsanitize=undefined,address -fno-sanitize-recover=all|"
"arm64|aarch64-linux-gnu-gcc|-O2 -static|qemu-aarch64"
"s390x_buyuk_endian|s390x-linux-gnu-gcc|-O2 -static|qemu-s390x"
"i686_32bit|i686-linux-gnu-gcc|-O2 -static|qemu-i386"
"armhf_32bit|arm-linux-gnueabihf-gcc|-O2 -static|qemu-arm"
)
# ayar kümeleri: farklı kod yolları ve hız seviyeleri. "varsayilan", "seviye0", "seviye1", "seviye2" ve "seviye3" bütün girdilerde,
# diğerleri yalnız t5, t6, t8'de. "hizli_ozel*": hızlı çekirdeğin açık ayar alanları (karma tablo, karma dizin, öteki ağaçlar).
# "ag_acik": varsayılan ayar + düzeltici ağ (başlıkta b5); "ozellik_*": model bileşenleri kapalı (başlıkta açık ayar bloğu).
# Küçük tablolar (-H/-K/-T 18) qemu altında hız için; "otomatik_tablo" dizi boyuna göre seçimi dener.
# 0.16'dan beri komut satırının varsayılanı -2; ana modelin kümeleri (eskiden bayraksız) en iyi oran seviyesini (-5) açıkça verir.
# Seviyeler 0–5 (0.18): 3 güçlü hızlı çekirdek ("guclu_*": açık ayar alanları, biçim 4 kimlik 6); ana model 4 ve 5. 0.17'nin hafif
# 3'ü kaldırıldı: dosyalarının yolu "hafif_eski3" kümesinde açık ayarla sınanır; 0.15'in 4'ü "eski_seviye4"te; sınır seviyesi kapalı.
KUCUK="-H 18 -K 18 -T 18 DNACM_R1B=18"
AYAR=(
"varsayilan|$KUCUK -5"
"otomatik_tablo|-5"
"kucuk_model|$KUCUK -5 DNACM_NN=0 DNACM_MX=1 DNACM_SSE=0"
"tekrarsiz|$KUCUK -5 DNACM_RM=0"
"zincir_agac_ir0|$KUCUK -5 -a zincir:TACG -i 0"
"indelsiz_k2siz|$KUCUK -5 DNACM_INDEL=0 DNACM_REPL=0 DNACM_K2=0 DNACM_PA=3 DNACM_PB=1 DNACM_RMAX=200"
"hafif_eski3|$KUCUK -4 -i 0 DNACM_K2=0 DNACM_MX=2 DNACM_SSE=0 DNACM_RMAX=16 DNACM_S11=8 DNACM_DGVT=20"
"seviye4|-4"
"seviye0|-0"
"seviye1|-1"
"seviye2|-2"
"seviye3|-3"
"hizli_ozel1|-2 DNACM_HCM=3,14 DNACM_HHB=16 DNACM_HNP=8 DNACM_HRK=14 DNACM_HIB=18 DNACM_HAGAC=0 DNACM_HVT=20 DNACM_HDW=32 DNACM_HDT=20"
"hizli_ozel2|-1 DNACM_HCM=2,5,9,16 DNACM_HHB=14 DNACM_HAGAC=1 DNACM_HLIM=7 DNACM_HCL=100 DNACM_HMSH=13"
"seviye5|-5"
"eski_seviye4|-4 DNACM_RMAX=16 DNACM_K2=0"
"buyuk_ayar|$KUCUK -5 DNACM_RMAX=128 DNACM_S11=32 DNACM_NN=1"
"ag_acik|$KUCUK -5 DNACM_NN=1"
"ozellik_511_ag|$KUCUK -5 DNACM_NN=1 DNACM_OZ=511"
"ozellik_kodonsuz|$KUCUK -5 DNACM_OZ=1023"
"ozellik_duzeltmesiz|$KUCUK -5 DNACM_OZ=1535 DNACM_NN=1"
"ozellik_hepsi_kapali|$KUCUK -5 DNACM_OZ=0 DNACM_YER=1 DNACM_NN=1"
"butce|-5 -M 1.2G"
"rejim_ozel|$KUCUK -5 DNACM_YER=1 DNACM_OZ=363 DNACM_YR=3,0,5,6,2 DNACM_HAR=4 DNACM_HAR2=2 DNACM_GCR=7 DNACM_HAE=3000,12000,30000 DNACM_HAE2=8000,8000,40000 DNACM_GCE=20000,26000,30000"
"rejim_alt|$KUCUK -5 DNACM_OZ=148"
"dg_kapali|$KUCUK -5 DNACM_DGVT=0"
"dg_esik20|$KUCUK -5 DNACM_DGVT=20"
"dg_ozel|$KUCUK -5 DNACM_DGVT=18 DNACM_DGNT=4 DNACM_DGM0=22 DNACM_DGGAMQ=30000 DNACM_DGLMAXQ=-131072 DNACM_K2=16"
"dg_kisa_tohum|-5 DNACM_RK=10 DNACM_R1B=20 DNACM_S11=32 DNACM_DGVT=21 -H 18 -K 18 -T 18"
"dg_seviye4_esik16|-4 DNACM_DGVT=16"
"sp_oto|$KUCUK -5 DNACM_DGVT=18"
"sp_bitisik|$KUCUK -5 DNACM_DGVT=18 DNACM_SP=0"
"sp_genel|$KUCUK -5 DNACM_DGVT=20 DNACM_SP=1111011001101111"
"sp_kodon_seviye4|-4 DNACM_DGVT=16 DNACM_SP=11011011011011011"
"sp_w11_dogrudan|-5 DNACM_DGVT=17 DNACM_SP=111010010100110111 DNACM_R1B=22 -H 18 -K 18 -T 18"
"sp_w14_karma|$KUCUK -5 DNACM_DGVT=19 DNACM_SP=111110010110101011011"
"sp_w9_dogrudan_k2siz|$KUCUK -5 DNACM_DGVT=14 DNACM_SP=111110011101 DNACM_K2=0 DNACM_S11=32"
"sp_w8_aciklik32|$KUCUK -5 DNACM_DGVT=12 DNACM_SP=10100000100000000000000101100101"
"hsp_genel|-2 DNACM_HSP=1110100110010101111"
"hsp_kodon|-2 DNACM_HSP=11011011011011011"
"hsp_ozel_karma|-2 DNACM_HCM=3,14 DNACM_HHB=16 DNACM_HNP=8 DNACM_HRK=14 DNACM_HIB=18 DNACM_HAGAC=0 DNACM_HVT=20 DNACM_HDW=32 DNACM_HDT=20 DNACM_HSP=1101110110111101100001"
"hsp_w8_aciklik32|-2 DNACM_HRK=8 DNACM_HSP=10100010000001000100010001000001"
"guclu_desen|-3 DNACM_HSP=1110100110010101111"
"guclu_kodon_deseni|-3 DNACM_HSP=11011011011011011"
"guclu_ek0_s1|-3 DNACM_HEK=0 DNACM_HS=1"
"guclu_ek31_s2|-3 DNACM_HEK=31 DNACM_HS=2 DNACM_HNP=12 DNACM_HSSEB=4"
"guclu_ek21_s8|-2 DNACM_HEK=21 DNACM_HS=8 DNACM_HNP=16 DNACM_HSSEB=8"
"guclu_karma|-3 DNACM_HCM=3,14 DNACM_HHB=16 DNACM_HS=3 DNACM_HEK=27 DNACM_HRK=14 DNACM_HIB=18 DNACM_HAGAC=0 DNACM_HVT=20 DNACM_HDW=32 DNACM_HDT=20 DNACM_HSP=1101110110111101100001"
"guclu_s16_rc0|-3 DNACM_HS=16 DNACM_HRC=0 DNACM_HEK=6 DNACM_HAGAC=1"
)
REF=gcc_O2
hata=0; ok_v=()
for v in "${VARYANT[@]}"; do
  IFS='|' read -r ad cc fl ko <<< "$v"
  if ! command -v $cc >/dev/null || { [ -n "$ko" ] && ! command -v $ko >/dev/null; }; then echo "ATLANDI  $ad (arac yok)"; continue; fi
  if $cc $fl -o "$W/bin/$ad" "$SRC" 2> "$W/bin/$ad.derleme"; then ok_v+=("$v"); else echo "DERLENEMEDI $ad"; cat "$W/bin/$ad.derleme"; hata=1; fi
done
kos() { local ko=$1; shift; if [ -n "$ko" ]; then timeout 3600 $ko "$@"; else timeout 3600 "$@"; fi; }
sikistir_hepsi() {   # $1 = varyant satırı
  IFS='|' read -r ad cc fl ko <<< "$1"
  for a in "${AYAR[@]}"; do
    IFS='|' read -r an ae <<< "$a"
    for f in "$GD"/*; do
      b=$(basename "$f")
      [ "$an" != varsayilan ] && [ "$an" != seviye0 ] && [ "$an" != seviye1 ] && [ "$an" != seviye2 ] && [ "$an" != seviye3 ] && [[ "$b" != t5* && "$b" != t6* && "$b" != t8* ]] && continue
      mkdir -p "$W/out/$ad/$an"
      envs=(); args=()
      for t in $ae; do if [[ $t == DNACM_* ]]; then envs+=("$t"); else args+=("$t"); fi; done
      cmd=(timeout 3600); [ -n "$ko" ] && cmd+=("$ko")
      env "${envs[@]}" "${cmd[@]}" "$W/bin/$ad" c -q "${args[@]}" "$f" "$W/out/$ad/$an/$b.vc" > /dev/null \
        || echo "SIKISTIRMA HATASI $ad $an $b" >> "$W/hatalar"
    done
  done
}
i=0
for v in "${ok_v[@]}"; do sikistir_hepsi "$v" & i=$((i+1)); if [ $((i % ${VC_PARALEL:-2})) -eq 0 ]; then wait; fi; done; wait
[ -f "$W/hatalar" ] && { cat "$W/hatalar"; hata=1; }
echo
printf "%-28s %-22s %-22s\n" varyant "sikistirma=referans" "referansi acma"
for v in "${ok_v[@]}"; do
  IFS='|' read -r ad cc fl ko <<< "$v"
  esit=0; fark=0; acik=0; yanlis=0
  for r in $(cd "$W/out/$REF" && find . -name '*.vc' | sort); do
    if cmp -s "$W/out/$REF/$r" "$W/out/$ad/$r"; then esit=$((esit+1)); else fark=$((fark+1)); echo "  FARK: $ad $r" >> "$W/farklar"; fi
    b=$(basename "$r" .vc)
    rm -f "$W/out/geri_$ad"
    if kos "$ko" "$W/bin/$ad" d -q "$W/out/$REF/$r" "$W/out/geri_$ad" > /dev/null 2>&1 && cmp -s "$W/out/geri_$ad" "$GD/$b"; then
      acik=$((acik+1)); else yanlis=$((yanlis+1)); echo "  ACMA YANLIS: $ad $r" >> "$W/farklar"; fi
  done
  printf "%-28s %-22s %-22s\n" "$ad" "$esit esit, $fark farkli" "$acik dogru, $yanlis yanlis"
  { [ $fark -gt 0 ] || [ $yanlis -gt 0 ]; } && hata=1
done
[ -f "$W/farklar" ] && head -20 "$W/farklar"
S="$W/bin/gcc_ubsan_asan"; [ -x "$S" ] || S="$W/bin/$REF"
echo; echo "Saglamlik ($(basename "$S")):"
if python3 -I "$BURASI/fuzz.py" "$S" 300 7; then :; else hata=1; fi
echo; if [ $hata -eq 0 ]; then echo "SONUC: HEPSI TAMAM (${#ok_v[@]} varyant)"; else echo "SONUC: HATA VAR"; fi
exit $hata
