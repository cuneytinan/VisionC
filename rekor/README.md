# Bütün insan genomu: 522.075.864 bayt

> **English summary.** The 3,117,292,070 bases of T2T-CHM13 v2.0 were compressed losslessly and without a reference to
> **522,075,864 bytes (1.3398 bits/base)**: `bayrak.gk2` (515,007,707 bytes, attached to the GitHub release) plus the network
> weights `r1v.gkw` (7,068,157 bytes, in this folder). The best entry in the HumanGenome table (cobilab) is JARVIS3 with
> 538,155,679 bytes. A 9.9M-parameter transformer mixes the predictions of a multi-stream copy of VisionC. Decompression is
> CPU-only and deterministic; it was verified on a separate machine (AMD Ryzen 7 9800X3D, 8 threads, 47.8 h): 0 differences,
> identical SHA-256. The build and verification commands below are plain shell.

T2T-CHM13 v2.0'ın 3.117.292.070 bazı, referans kullanılmadan ve kayıpsız olarak **522.075.864 bayta (1,3398 bit/baz)**
sıkıştırıldı. HumanGenome tablosunda (cobilab) en iyi sonuç JARVIS3'ün 538.155.679 baytı (1,3811); bu dosya ondan
16.079.815 bayt (%2,99) küçük.

**Durum (19 Aralık 2026):** açma doğrulandı. Ayrı bir makinede (AMD Ryzen 7 9800X3D, 8 iş parçacığı, yalnız CPU)
3.117.292.070 baz 47,8 saatte (ortalama 18.117 baz/s) açıldı; özgün diziyle fark 0, sha256'lar aynı.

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
- Kazanç: akış VisionC'nin 16 akışlı hâlinden %5,9 küçük (515,0 / 547,1 MB); ağırlık dahil, VisionC 0.15.2'nin tek akışlı en iyi
  sonucundan (542.468.480) %3,8, bugünkü `-5`'ten (532.563.940) %2,0 küçük.

## Hız ve bellek

- **Kodlama:** 64 çekirdekli AMD EPYC 7B12, 64 işçi, ~13,5 saat (önce VisionC'nin tahmin dökümü üretilir; ağın eğitimi bu
  süreye dahil değil).
- **Açma:** 8 çekirdekli Ryzen 7 9800X3D, ortalama 18.117 baz/s, 47,8 saat; ~18 GB RAM.

Karşılaştırma için VisionC `-5` tek başına aynı genomu tek çekirdekte 337 dakikada, 11,3 GiB bellekle sıkıştırıyor (VisionC 0.18 ile
ölçüldü; 0.19 ve 0.20'de bu seviye daha hızlı).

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

- Kodlama AMD EPYC 7B12'de (Zen 2, AVX2), açma ayrı bir makinede AMD Ryzen 7 9800X3D'de (Zen 5, AVX-512) yapıldı:
  172.065 saniye (47,8 saat), fark 0, `cmp` bayt bayt aynı. Açılan dizinin (`acilan.u8`, 0–3 baytları) sha256'sı
  `d6642ddbf1cd3d2f5f709cb7dc4451760abe4ce48897d1275b0a9be6d6630ee6`; `prep.py`'nin resmî dosyadan ürettiği `seq.u8` ile aynı.
  ACGT metnine çevrilmiş hâlinin sha256'sı `a6e4a74516252f28ac61291c9e11eba9e9cd53a576e014b3dfd51e4816333080` (`prep.py`'nin
  `HS.seq`'i ile aynı). `r1v.gkw`'den kurulan modelin sha256'sı
  `1059eaad18893a6f9cf9a5e18d048ff16f331805657300c01e87f38c2ca5732c`; kodlamada kullanılan modelle aynı.
  Parçaların ardışık sha256'sı (başlıktan sonraki gövde) kodlayıcıdakiyle aynı:
  `1f0ac4704c8f388b324071b26e8b55db80e67764190d7cb2b387bb14021affc7`.
- Yayımlanan dosyalardan ikinci tam açma (21–23 Aralık 2026): `bayrak.gk2` ile `r1v.gkw` tek dosyada birleştirildi ve kodlayan
  makineden ayrı, kiralık bir makinede (AMD Ryzen 7 9800X3D, 8 iş parçacığı, yalnız CPU), buradaki kaynakları içeren tek
  dosyalık bir açıcıyla baştan sona açıldı: 167.833 saniye (46 saat 37 dakika, ortalama 18.574 baz/s), fark 0. Açılan dizinin
  sha256'ları yukarıdakilerle aynı (0–3 baytları `d6642ddb…`, ACGT metni `a6e4a745…`). Kullanılan betik,
  karşılaştırma için resmî genomu ancak açma bittikten sonra indiriyor.

## VisionC ile ilişkisi

Bu bir VisionC seviyesi değil; VisionC'nin modelini taban olarak kullanan ayrı bir araç. VisionC'nin kendisi
(`src/visionc.c`) bu klasöre bağlı değil; en iyi oran seviyesi `-5` aynı genomu tek başına 532.563.940 bayta sıkıştırıyor.
