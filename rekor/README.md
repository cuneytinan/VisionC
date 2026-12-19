# Bütün insan genomu: 522.075.864 bayt

T2T-CHM13 v2.0'ın 3.117.292.070 bazı, referans kullanılmadan ve kayıpsız olarak **522.075.864 bayta (1,3398 bit/baz)**
sıkıştırıldı. HumanGenome tablosunda (cobilab) en iyi sonuç JARVIS3'ün 538.155.679 baytı (1,3811); bu dosya ondan
16.079.815 bayt (%2,99) küçük.

**Durum (19 Aralık 2026):** dosya yazıldı. Açma doğrulaması ayrı bir makinede sürüyor: genomun %80'i açıldı, fark 0.
Tamamlanınca sonuç buraya yazılacak.

## Sayılan dosyalar

| Dosya | Bayt | sha256 | Nerede |
|---|---|---|---|
| `bayrak.gk2` | 515.007.707 | `dd249adf…4d92ea` | GitHub sürüm eki (100 MB'tan büyük; depoda değil) |
| `r1v.gkw` | 7.068.157 | `a3d6ce9c…b4bef` | bu klasör (sinir ağının ağırlıkları) |
| **Toplam** | **522.075.864** | | |

Tam sha256 değerleri `SHA256.txt`'de. Açıcının kaynağı (`acici_kaynak/`) boyuta sayılmadı; tablodaki öbür araçlarda da
sayılmıyor. `gk2.c`, `visionc_cok.c` ve `prep.py` xz ile 60.424 bayt tutuyor; eklenirse toplam 522.136.288 bayt (yine %2,98 küçük).

Girdi notu: tablonun girdisi (`seqtk seq -U chm13v2.0.fa.gz | tr -d -c ACGT`) FASTA başlıklarından gelen 50 harf daha
içeriyor (3.117.292.120). Bu dosya yalnız 25 kaydın bazlarını kodluyor. JARVIS3'ün Run56 ayarı aynı girdide 539.137.296 bayt
veriyor (tablodaki satırı 539.129.963).

## Yöntem

- **Taban model:** VisionC 0.15.2'nin en iyi oran seviyesinden (bugünkü `-5`; burada `-M 13.7G` düzeni, H=27 K=26 T=26)
  türetilmiş çok akışlı bir kopya (`visionc_cok.c`). Tahmin yolu tamamen tamsayı. Genom 16 akışa bölünüp aynı anda ilerliyor
  (tek akışa göre %0,45 bedel).
- **Karıştırıcı:** 9,9 milyon parametreli küçük bir transformer. Her bazda VisionC'nin tahminlerini girdi olarak alıp son
  olasılığı veriyor; her akışta son 512 bazı görüyor. Ağırlıklar bu genom üzerinde GPU'da eğitildi ve boyuta sayıldı
  (`r1v.gkw`, bf16).
- **Açma yalnız CPU'da ve belirlenimci:** bf16 ağırlık, int8 anahtar/değer önbelleği, libm yok (`-ffp-contract=off`).
- Kazanç: akış VisionC'nin 16 akışlı hâlinden %5,9 küçük (515,0 / 547,1 MB); ağırlık dahil, VisionC `-5`'in tek akışlı en iyi
  sonucundan (542.468.480) %3,8 küçük.

## Hız ve bellek

- **Kodlama:** 64 çekirdekli AMD EPYC 7B12, 64 işçi, ~13,5 saat (önce VisionC'nin tahmin dökümü üretilir).
- **Açma:** 8 çekirdekli Ryzen 7 9800X3D, ~18.600 baz/s, ~2 gün; ~18 GB RAM.

Karşılaştırma için VisionC `-5` tek başına aynı genomu tek çekirdekte 358 dakikada, 10,5 GiB bellekle sıkıştırıyor.

## Açmak ve doğrulamak (Linux, gcc + OpenMP)

`bayrak.gk2`'yi sürüm ekinden indirip bu klasöre koy:

```
sha256sum -c SHA256.txt
cd acici_kaynak
gcc -O3 -march=native -ffp-contract=off -Wno-array-bounds -DVC_LIB -c visionc_cok.c -o vc_lib.o
gcc -O3 -march=native -ffp-contract=off -fopenmp -DBF16W -DI8KV -DVC_LIVE -o gk2v gk2.c vc_lib.o -lm
./gk2v w ../r1v.gkw m_ac.bin
OMP_NUM_THREADS=8 ./gk2v d m_ac.bin ../bayrak.gk2 acilan.u8 -v 13.7G
```

`acilan.u8` bazları 0–3 (A C G T) olarak verir; metne çevirmek için `tr '\000\001\002\003' 'ACGT' < acilan.u8`.
Karşılaştırma: resmî dosya `chm13v2.0.fa.gz` (981.185.361 bayt, sha256 `f274b0ee8bc1bca18d231d0eb80d764650d7f02d1fe07c43819e21168224304d`,
human-pangenomics S3 deposu, `T2T/CHM13/assemblies/analysis_set/`) `python3 prep.py chm13v2.0.fa.gz d` ile hazırlanır;
`cmp acilan.u8 d/seq.u8` fark vermemeli.

Kodlama tarafı: `enc.sh` (parçalı, çok işçili kodlama; parçalar açma makinesine HTTP ile aktarıldı) ve `dec.sh` (kodlama
sürerken parçaları sırayla açan makine).

## Doğrulama

- Kodlama sürerken parçalar ayrı bir makinede, kodlayıcıdan farklı bir işlemci neslinde (Zen 2 / AVX2 → Zen 5 / AVX-512)
  canlı VisionC ile açılıyor; şimdiye kadar fark 0. Parçaların ardışık sha256'sı (başlıktan sonraki gövde):
  `1f0ac4704c8f388b324071b26e8b55db80e67764190d7cb2b387bb14021affc7`.
- Planlanan: yayımlanan dosyalardan, orijinal genomun bulunmadığı başka bir makinede bağımsız açma.

## VisionC ile ilişkisi

Bu bir VisionC seviyesi değil; VisionC'nin modelini taban olarak kullanan ayrı bir araç. VisionC'nin kendisi
(`kod/visionc.c`) bu klasöre bağlı değil; en iyi oran seviyesi `-5` aynı genomu tek başına 542.468.480 bayta sıkıştırıyor.
