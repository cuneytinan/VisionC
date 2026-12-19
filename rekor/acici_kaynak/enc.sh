#!/usr/bin/env bash
# enc.sh — encoder machine (many cores). Run with nohup:  nohup bash enc.sh WORKERS THREADS > enc.nohup 2>&1 &
# Steps (each skipped when already done; safe to run again):
#  1. genome from the official S3 + sha256, prep, sha256 of seq.u8 / HS.seq against the Vast run
#  2. build vd_cok + gk2; model from r1v.gkw (sha256 against the Vast run)
#  3. VisionC dump (16 streams, level 6, -M 13.7G) in the background, one core
#  4. serve the finished segments over HTTP (port 10100, secret path) for the decoder machine
#  5. WORKERS parallel encoder jobs (THREADS threads each): segment k (G 200000 steps) once the dump has passed its end;
#     each finished segment gets p.%06d.ok = "sha256 size <E line>"
#  6. when all segments and the dump are done: join -> bayrak.gk2, sizes and sha256 -> sonuc.txt
set -u
W=${GR_W:-/workspace/w}; D=$W/d; cd "$W" || exit 1
export PATH=/venv/main/bin:$PATH
WK=${1:-64}; TH=${2:-2}
log() { echo "[$(date -u '+%m-%d %H:%M:%S') UTC] $*" | tee -a "$W/enc.log"; }
die() { log "HATA: $*"; exit 1; }
fp() { grep " $1\$" "$W/son_parmakizi.txt" | cut -d' ' -f1; }
ok_sha() { [ "$(sha256sum "$1" | cut -d' ' -f1)" = "$2" ]; }
N=${GR_N:-3117292070}; S=${GR_S:-16}; B=${GR_B:-512}; G=${GR_G:-200000}; VB=${GR_VB:-13.7G}  # GR_* only for tests
LS=$(( (N + S - 1) / S )); NSEG=$(( (LS + G - 1) / G ))
mkdir -p "$D" seg pub
log "== enc.sh: $(nproc) is parcacigi ($(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | xargs)), $WK is x $TH, $NSEG parca"

if [ -z "${GR_SKIP_SETUP:-}" ]; then
# 1. genome
GS=f274b0ee8bc1bca18d231d0eb80d764650d7f02d1fe07c43819e21168224304d
U=https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz
if [ ! -s "$D/seq.u8" ]; then
  wget -q -c -O "$D/g.fa.gz" "$U" && ok_sha "$D/g.fa.gz" $GS || die "genom indirilemedi / sha"
  python3 prep.py "$D/g.fa.gz" "$D" 2>&1 | tail -1 | tee -a enc.log; rm -f "$D/g.fa"
fi
ok_sha "$D/seq.u8" "$(fp d/seq.u8)" && ok_sha "$D/HS.seq" "$(fp d/HS.seq)" || die "seq.u8 / HS.seq sha farkli"
log "genom tamam (sha Vast ile ayni)"

# 2. build + model
ok_sha gk2.c "$(fp gk2.c)" || log "not: gk2.c parmak izi listesindekinden yeni (beklenen: D kipi eklendi)"
ok_sha visionc_cok.c "$(fp visionc_cok.c)" || die "visionc_cok.c farkli"
[ -x vd_cok ] || gcc -O3 -march=native -Wno-array-bounds -o vd_cok visionc_cok.c -lm || die "vd_cok"
[ -x gk2 ] || gcc -O3 -march=native -ffp-contract=off -fopenmp -DBF16W -DI8KV -o gk2 gk2.c -lm || die "gk2"
./gk2 t 2>&1 | tail -1 | tee -a enc.log
[ -s m_r1v_q.bin ] || ./gk2 w r1v.gkw m_r1v_q.bin > /dev/null
ok_sha m_r1v_q.bin "$(fp m_r1v_q.bin)" || die "model farkli"
log "derleme + model tamam"

fi
# 3. dump in the background
dump_ok() { [ -f "$D/vc16.ok" ]; }
if ! dump_ok && ! pgrep -f "[v]d_cok c -6 -M 13.7G" > /dev/null; then
  rm -f "$D/vc16_HS.pv" "$D/vc16_HS.info"
  log "VisionC dokumu basliyor"
  ( env DNACM_DOKUM="$D/vc16_HS" DNACM_COK=16 ./vd_cok c -6 -M 13.7G "$D/HS.seq" "$D/HS_vc16.vc" > "$W/vc16.out" 2>&1
    if grep -aq "^DOKUM: [0-9]" "$W/vc16.out"; then
      grep -a "^DOKUM: [0-9]" "$W/vc16.out" >> "$W/enc.log"
      if ok_sha "$D/vc16_HS.pv" "$(fp d/vc16_HS.pv)"; then echo "[dokum] sha256 Vast ile BIREBIR ayni" >> "$W/enc.log"
      else echo "[dokum] sha256 Vast'takinden FARKLI (kodlama/acma yine tutarli)" >> "$W/enc.log"; fi
      touch "$D/vc16.ok"
    else echo "[dokum] HATA: DOKUM satiri yok" >> "$W/enc.log"; fi ) &
  sleep 30
fi
dump_steps() {
  if dump_ok; then echo "$LS"; return; fi
  local t; t=$(tail -c 3000 "$W/vc16.out" 2> /dev/null | tr '\r' '\n' | grep -a "cok akis" | tail -1 | sed -n 's/.* \([0-9.]*\)\/[0-9.]* M baz.*/\1/p')
  [ -z "$t" ] && { echo 0; return; }
  awk -v m="$t" -v s=$S 'BEGIN { v = int(m * 1e6 / s) - 20000; print (v > 0 ? v : 0) }'
}

# 4. HTTP for the decoder (secret path)
[ -s pub.secret ] || head -c 16 /dev/urandom | od -An -tx1 | tr -d ' \n' > pub.secret
ln -sfn "$W/seg" "pub/$(cat pub.secret)"
pgrep -f "[h]ttp.server 10100" > /dev/null || nohup python3 -m http.server 10100 --bind 0.0.0.0 --directory "$W/pub" > "$W/http.log" 2>&1 &   # 10100: a direct Vast port (6006 sits behind the portal proxy, which asks for a login)
log "parcalar HTTP 10100/<gizli yol> uzerinden sunuluyor"

# 5. workers
rm -rf seg/claim.*            # stale claims of a previous run (no worker is running now)
worker() {
  local id=$1 k f end r
  while true; do
    k=0; while [ $k -lt $NSEG ]; do
      f=$(printf "seg/p.%06d" $k)
      if [ ! -f "$f.ok" ] && mkdir "seg/claim.$k" 2> /dev/null; then break; fi
      k=$((k + 1))
    done
    [ $k -ge $NSEG ] && return
    end=$(( (k + 1) * G )); [ $end -gt $LS ] && end=$LS
    while [ "$(dump_steps)" -lt $end ]; do sleep 30; done
    r=$(OMP_NUM_THREADS=$TH ./gk2 E m_r1v_q.bin "$D/seq.u8" 0 $N $S $B $G "seg/w$id" -k $k -K 100000 -x "$D/vc16_HS.pv" 2>&1 | grep "^segment" | tail -1)
    if [ -s "$(printf "seg/w%d.%06d" $id $k)" ] && [ -n "$r" ]; then
      mv "$(printf "seg/w%d.%06d" $id $k)" "$f"
      echo "$(sha256sum "$f" | cut -d' ' -f1) $(stat -c %s "$f") $r" > "$f.ok.tmp" && mv "$f.ok.tmp" "$f.ok"
    else log "HATA: parca $k: $r"; rmdir "seg/claim.$k"; sleep 60; fi
  done
}
PIDS=(); for i in $(seq 1 "$WK"); do worker "$i" & PIDS+=($!); sleep 0.2; done
( while sleep 600; do n=$(ls seg/*.ok 2> /dev/null | wc -l); log "durum: $n / $NSEG parca, dokum adimi $(dump_steps) / $LS, yuk $(cut -d' ' -f1 /proc/loadavg)"; [ "$n" -ge "$NSEG" ] && break; done ) &
wait "${PIDS[@]}"            # the workers only (the HTTP server keeps serving)
while ! dump_ok && pgrep -f "[v]d_cok c -6 -M 13.7G" > /dev/null; do sleep 60; done

# 6. join
n=$(ls seg/*.ok | wc -l); [ "$n" -eq "$NSEG" ] || die "eksik parca: $n / $NSEG"
dump_ok || die "dokum dogrulanmadi"
./gk2 J bayrak.gk2 0 $N $S $B $G $NSEG seg/p | tee -a enc.log
G2=$(stat -c %s bayrak.gk2); GW=$(stat -c %s r1v.gkw)
{ echo "GenomRekor bayrak surumu — gercek dosya ($(date -u '+%F %H:%M') UTC, kodlayan: $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | xargs))"
  echo "bayrak.gk2  $G2 bayt  sha256 $(sha256sum bayrak.gk2 | cut -d' ' -f1)"
  echo "r1v.gkw     $GW bayt  sha256 $(sha256sum r1v.gkw | cut -d' ' -f1)"
  echo "TOPLAM      $((G2 + GW)) bayt (= $(awk -v b=$((G2 + GW)) 'BEGIN { printf "%.6f", b / 1e6 }') MB), acici kaynagi haric"
  echo "parcalarin ardisik sha256: $(cat $(printf "seg/p.%06d " $(seq 0 $((NSEG - 1)))) | sha256sum | cut -d' ' -f1)"
} | tee sonuc.txt | tee -a enc.log
cp sonuc.txt bayrak.gk2 seg/ 2> /dev/null
log "== kodlama bitti"
