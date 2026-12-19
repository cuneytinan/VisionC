#!/usr/bin/env bash
# dec.sh — decoder machine (big-cache 8-core CPU). Run with nohup:  nohup bash dec.sh http://IP:PORT/SECRET > dec.nohup 2>&1 &
# Needs only the record's files: the segments (from the encoder machine, as they are finished) and r1v.gkw;
# VisionC runs live. The genome is downloaded independently, only to check the result.
set -u
W=${GR_W:-/workspace/w}; D=$W/d; cd "$W" || exit 1
export PATH=/venv/main/bin:$PATH
URL=${1:?encoder URL}
log() { echo "[$(date -u '+%m-%d %H:%M:%S') UTC] $*" | tee -a "$W/dec.log"; }
die() { log "HATA: $*"; exit 1; }
fp() { grep " $1\$" "$W/son_parmakizi.txt" | cut -d' ' -f1; }
ok_sha() { [ "$(sha256sum "$1" | cut -d' ' -f1)" = "$2" ]; }
N=${GR_N:-3117292070}; S=${GR_S:-16}; B=${GR_B:-512}; G=${GR_G:-200000}; VB=${GR_VB:-13.7G}  # GR_* only for tests
LS=$(( (N + S - 1) / S )); NSEG=$(( (LS + G - 1) / G ))
mkdir -p "$D" seg
log "== dec.sh: $(nproc) is parcacigi ($(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | xargs))"

if [ -z "${GR_SKIP_SETUP:-}" ]; then
# build + model first (the decoder can start before the genome is here)
ok_sha visionc_cok.c "$(fp visionc_cok.c)" || die "visionc_cok.c farkli"
F="-O3 -march=native -ffp-contract=off -fopenmp"
[ -x gk2v ] || { gcc -O3 -march=native -ffp-contract=off -Wno-array-bounds -DVC_LIB -c visionc_cok.c -o vc_lib.o && gcc $F -DBF16W -DI8KV -o gk2 gk2.c -lm && gcc $F -DBF16W -DI8KV -DVC_LIVE -o gk2v gk2.c vc_lib.o -lm; } || die "derleme"
./gk2 t 2>&1 | tail -1 | tee -a dec.log
[ -s m_ac.bin ] || ./gk2 w r1v.gkw m_ac.bin > /dev/null
ok_sha m_ac.bin "$(fp m_r1v_q.bin)" || die "model farkli"
log "derleme + model (r1v.gkw'den) tamam"

# genome, only for checking (-c and the final cmp)
GS=f274b0ee8bc1bca18d231d0eb80d764650d7f02d1fe07c43819e21168224304d
U=https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz
if [ ! -s "$D/seq.u8" ]; then
  wget -q -c -O "$D/g.fa.gz" "$U" && ok_sha "$D/g.fa.gz" $GS || die "genom indirilemedi / sha"
  python3 prep.py "$D/g.fa.gz" "$D" 2>&1 | tail -1 | tee -a dec.log; rm -f "$D/g.fa"
fi
ok_sha "$D/seq.u8" "$(fp d/seq.u8)" || die "seq.u8 sha farkli"
log "karsilastirma icin genom hazir"

fi
# pull the segments in order (each checked against the encoder's sha256)
( for k in $(seq 0 $((NSEG - 1))); do
    f=$(printf "seg/p.%06d" $k); [ -f "$f.ok" ] && continue
    until curl -sf -o "$f.ok.r" "$URL/$(basename "$f").ok"; do sleep 30; done
    read -r h sz _ < "$f.ok.r"
    for t in 1 2 3 4 5; do
      curl -sf -o "$f.part" "$URL/$(basename "$f")" && ok_sha "$f.part" "$h" && [ "$(stat -c %s "$f.part")" = "$sz" ] && break
      log "parca $k indirme denemesi $t basarisiz"; sleep 30
    done
    ok_sha "$f.part" "$h" || { log "HATA: parca $k sha tutmadi"; exit 1; }
    mv "$f.part" "$f" && mv "$f.ok.r" "$f.ok"
  done; log "butun parcalar indi" ) &

# decode as the segments arrive
log "acma basliyor (canli VisionC, ${GR_TH:-8} is parcacigi)"
GLIBC_TUNABLES=glibc.malloc.hugetlb=1 OMP_NUM_THREADS=${GR_TH:-8} OMP_PLACES=cores OMP_PROC_BIND=spread ./gk2v D m_ac.bin seg/p 0 $N $S $B $G $NSEG acilan.u8 -v "$VB" -c "$D/seq.u8" > dec_out.txt 2> dec_err.txt
cat dec_out.txt | tee -a dec.log
a=$(sha256sum acilan.u8 | cut -d' ' -f1)
if cmp -s acilan.u8 "$D/seq.u8" && [ "$a" = "$(fp d/seq.u8)" ]; then
  log "KAYIPSIZ: acilan genom asliyla bayt bayt ayni (cmp), sha256 $a"
  hs=$(tr '\000\001\002\003' 'ACGT' < acilan.u8 | sha256sum | cut -d' ' -f1); [ "$hs" = "$(fp d/HS.seq)" ] && log "ACGT metni sha256 $hs = HS.seq"
else log "HATA: acilan genom asliyla AYNI DEGIL (sha256 $a)"; fi
log "parcalarin ardisik sha256: $(cat $(printf "seg/p.%06d " $(seq 0 $((NSEG - 1)))) | sha256sum | cut -d' ' -f1)"
log "== acma bitti"
