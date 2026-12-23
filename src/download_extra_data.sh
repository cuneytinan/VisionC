#!/usr/bin/env bash
# Ek veri setleri: sinek genomu (Drosophila melanogaster, UCSC dm6) ve DNA sıkıştırma kıyas derlemi (DNAcorpus;
# Pratas ve Pinho, 2018: 15 dizi, bakteriden insana; içinde Drosophila miranda da var).
# Dosyaları indirir, sha256 ve boylarını yazar. ACGT akışına çevirme ayrı adımdır (src/prep.py).
#
# Kullanım:  bash src/download_extra_data.sh [hedef_klasör]     (varsayılan: ./extra_data)
# Gerekenler: curl, sha256sum
set -euo pipefail

HEDEF="${1:-extra_data}"
mkdir -p "$HEDEF"
cd "$HEDEF"

indir () {    # indir <url> <dosya>
  if [ -s "$2" ]; then echo "var: $2"; return; fi
  echo "indiriliyor: $1"
  curl -fL --retry 3 -o "$2.yarim" "$1"
  mv "$2.yarim" "$2"
}

indir https://hgdownload.soe.ucsc.edu/goldenPath/dm6/bigZips/dm6.fa.gz dm6.fa.gz
indir https://sweet.ua.pt/pratas/datasets/DNACorpus.zip DNACorpus.zip

echo
echo "== sha256 ve boy"
for f in dm6.fa.gz DNACorpus.zip; do
  printf '%s  %s bayt\n' "$(sha256sum "$f")" "$(stat -c %s "$f")"
done | tee KAYNAK.txt
# 2026-12-14'te indirilen dosyaların özetleri (seviye tablosu bunlarla ölçüldü). Kaynak dosyayı değiştirirse uyarır.
sha256sum -c - <<'OZET' || { echo "UYARI: indirilen dosya 2026-12-14'teki sürümden farklı; sonuçlar birebir tekrar üretilemeyebilir"; exit 1; }
2fcace3b24c50300d8ced6ad8fb465ac51cb4820cc20ad6ff801aabd7046aa82  dm6.fa.gz
c6e8b5208a70915dcfeddcef76fb7935816eff2545f5706f652d1f4b11dfe23f  DNACorpus.zip
OZET
echo "tamam: $(pwd)"
