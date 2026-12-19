# VisionC

Kayıpsız DNA sıkıştırıcı. Tek C dosyası, bağımlılık yok, kayan nokta yok.

- FASTA dosyalarını (çok kayıtlı, küçük harf maskeli, N/IUPAC harfli, CRLF satır sonlu) ve düz dizileri **bayt bayt**
  geri getirecek şekilde sıkıştırır. DNA olmayan dosyaları (protein, metin, ikili) genel bir metin modeliyle sıkıştırır.
- Çekirdek tamamen tamsayıdır: aynı girdi her derleyicide (gcc, clang, -O0…-O3, -ffast-math) ve her işlemcide
  (x86-64, ARM64, büyük-endian s390x, 32 bit x86 ve ARM) **aynı dosyayı** üretir. Bir makinede sıkıştırılan dosya
  başka bir makinede açılır.
- Altı seviye: `-0` (desen aramadan 2 bit, disk hızında) ile `-5` (en iyi oran) arası. Varsayılan `-2` bütün insan
  genomunu 6 dakikada ve 1,5 GiB bellekle 1,458 bit/baza indirir; `-5` 1,392 bit/baza, 10,5 GiB bellekle. Ölçümler ve
  başka araçlarla karşılaştırma aşağıda.
- Protein kodlayan diziyi tanır (kodon modeli): okuma çerçevesini ve zinciri izler. Bakteri genomlarında dosya %2,4–3,3
  küçülür; insan DNA'sında etkisizdir.
- Sürüm: **0.16**.

## Sonuçlar

Bu bölümün amacı araçları yarıştırmak değil, her seviyenin nerede durduğunu göstermek. VisionC'de oran, işlemci süresi,
bellek ve disk eksenleri birlikte, olabildiğince dengede tutulmaya çalışıldı. Tablolarda her VisionC seviyesi, bu eksenlerde
ona en yakın noktada duran başka bir aracın ayarıyla yan yana veriliyor. Çoğu yerde bu araç JARVIS3, çünkü ölçtüğümüz araçlar
arasında en geniş seviye yelpazesine ve en iyi orana sahip olan o.

İnsan kromozomu 21 (38 M baz). Bütün araçlar aynı makinede, aynı koşuda ölçüldü (2 çekirdekli sanal makine, makinede başka
iş yokken; 15 Aralık 2026). Tabloda VisionC'nin yanında JARVIS3 (cobilab, Aveiro Üniversitesi) duruyor, çünkü ölçtüğümüz
araçlar arasında oranı en iyi olan o; öteki araçlar tablonun altında. VisionC satırları açılıp özgün diziyle karşılaştırıldı:

| Araç ve seviye | Bayt | bit/baz | Sıkıştırma | Bellek |
|---|---|---|---|---|
| VisionC -0 (2 bit, desen aramaz) | 9.509.679 | 2,0000 | 0,1 s | 11 MB |
| VisionC -1 | 8.260.447 | 1,7373 | 2,4 s | 42 MB |
| JARVIS3 -l 16 | 7.776.574 | 1,6355 | 12,1 s | 206 MB |
| JARVIS3 -l 26 | 7.425.925 | 1,5618 | 43,6 s | 3.960 MB |
| **VisionC -2 (varsayılan)** | **7.387.885** | **1,5538** | **6,3 s** | **117 MB** |
| VisionC -3 | 7.287.297 | 1,5326 | 69 s | 162 MB |
| JARVIS3 -l 33 | 7.228.868 | 1,5203 | 155 s | 1.294 MB |
| VisionC -4 | 7.211.891 | 1,5168 | 161 s | 621 MB |
| JARVIS3 -l 36 (en iyi seviyesi) | 7.208.796 | 1,5161 | 456 s | 5.338 MB |
| **VisionC -5** | **7.199.629** | **1,5142** | **258 s** | **749 MB** |

Aynı koşuda öteki araçlar (bit/baz, sıkıştırma süresi): GeCo3 -l 8 1,5806 (92 s); NAF --level 22 1,7755 (32 s);
zstd -19 1,7752 (57 s); xz -9e 1,7757 (66 s); bzip2 -9 2,0590 (3,1 s). `-0` ve `-1`'in belleği seviye tablosundan
(kıyas betiğinin ölçümü bu kadar küçük değerlerde kendi ~89 MB'lık tabanını gösteriyor).

Hızlı uçta `-2`'nin dosyası JARVIS3 -l 16'nınkinden %5,0, -l 26'nınkinden %0,5 küçük; süre ve bellek tabloda. En iyi
oran ucunda `-5` ile JARVIS3 -l 36 birbirine çok yakın (%0,13 fark); `-4` ile -l 33 arasındaki fark %0,23. Açma süresi
sıkıştırmayla aynıdır. Süreler koşudan koşuya
±%10 oynar. Ham satırlar: `sonuclar/kiyas.csv` (o koşunun seviye adlarıyla: bugünkü `-4` orada `-5`, `-5` orada `-6`;
Pareto: `sonuclar/pareto.html`).

**Seviye tablosu.** 32 veride (bizim veri setimiz, DNAcorpus'un 17 dizisi, sinek genomu ve bütün insan genomu), tek makinede
(8 çekirdekli dizüstü, WSL2); 201 ölçümün hepsi açılıp özgün diziyle karşılaştırıldı: `sonuclar/seviye_tablosu_v0152.txt`
(ham satırlar `.csv`; kit `kit_tablo/`). Tablo 0.15.2 ile ölçüldü; 0.16 aynı dosyaları veriyor, yalnız numaralar değişti:
tablodaki `-0`…`-3` aynı, `-5` bugünkü `-4`; tablodaki `-4` 0.16'da yok; bugünkü `-5` (tablodaki `-6`) bütün genomda ayrıca
ölçüldü. Seçim için özet (bugünkü numaralarla):

- **Çok küçük dosyalar (≲50 KB: virüs, mitokondri):** seviyeler arasındaki fark %1'in altında; en hızlısı yeter (güve
  mitokondrisinde en küçük dosyayı `-1` veriyor: 3.232 bayt, `-4` 3.267).
- **Bakteri ve arke:** `-3` (kodon modeli): `-2`'den %3,2–4,6 küçük, birkaç saniyede. `-4` yalnız %0,1–0,2 ekliyor.
- **Ökaryot kromozomları ve genomları:** `-2` dakikalar içinde ve `-1`'den belirgin biçimde küçük (insanda %8–11). `-3` → `-4`
  dosyayı %0,05–2,9 küçültüyor (insanda %1,0–1,6; zebra balığı %2,9), süreyi 2,1–2,7 kat uzatıyor. `-4` → `-5` bütün insan
  genomunda %1,05 (süre 2 kat, bellek 3 kat); kromozom 21'de %0,17. En iyi oran `-5`'te.
- **Bellek (`-M`):** kromozom boyunda varsayılan tablolar doyuma yakın. Kromozom 21'de `-M 4G`, `-3`'ü %0,26, `-4`'ü %0,05
  küçültüyor, belleği ise 5–19 kat artırıyor. 268 M bazdan büyük dizide bütçe kendiliğinden ayrılır (aşağıda). Bütün genomda
  ise fark büyük: `-5`'te büyük düzen dosyayı %0,74 küçültüyor (bellek 3,6 → 10,5 GiB); 0.16'dan beri `-5` büyük dizide bu
  düzeni kendiliğinden kullanır.
- **Neden varsayılan `-2`:** `-1`'den `-2`'ye geçiş süreyi 2,6 katına çıkarıp insanda %8–11 kazandırıyor; `-2`'den `-3`'e
  geçiş süreyi ~11 katına (genomda 13,5 katına) çıkarıp insanda %1,2–1,9 kazandırıyor. Bakteride `-3` %3–4 kazandırır
  (kodon modeli), birkaç saniyede.

Öteki geliştirme verileri (VisionC `-5`; 0.14, 0.15.2 ve 0.16 aynı dosyayı veriyor; JARVIS3 sütunu ölçtüğümüz en iyi
seviyesi):

| Veri | VisionC bit/baz | JARVIS3 bit/baz |
|---|---|---|
| İnsan chr20, 8 M baz | 1,5215 | 1,5295 |
| İnsan chr21, 5 M baz | 1,2059 | 1,2144 |
| İnsan chr21, 1 M baz | 1,7206 | 1,7273 |
| E. coli (4,6 M baz) | 1,8122 | 1,8717 |
| Güve mitokondrisi (15 KB) | 1,6632 | 1,7085 |

**Kodon modeli (0.14).** E. coli'de dosya 0.13'e göre %2,7 küçüldü (1.080.385 → 1.050.776 bayt); ana modelin en hafif seviyesi
`-3` bile (0.15.2: 1.052.542 bayt, birkaç saniye) 0.13'ün varsayılan seviyesinden küçük dosya veriyor. Geliştirmede hiç
kullanılmamış verilerde tek ölçüm (`-5`, 0.14'ten 0.16'ya aynı dosya; "kodonsuz" aynı programın kodon modeli
kapalı hâli; JARVIS3 sütunu denenen seviyelerin en iyisi: küçük genomlarda -l 12, 16, 20, 24; kivi ve insan kromozomunda
ayrıca -l 26, 33, 36):

| Veri | Baz | Kodonsuz (bayt) | VisionC -5 (bayt, bit/baz) | Fark | JARVIS3 (bayt) |
|---|---|---|---|---|---|
| *Bacteroides fragilis* | 5.248.938 | 1.241.930 | **1.212.076** (1,8474) | −%2,40 | 1.263.933 |
| *Haemophilus influenzae* | 1.890.469 | 430.570 | **416.433** (1,7622) | −%3,28 | 438.686 |
| *Candidatus* Portiera (iç ortakyaşar) | 358.242 | 78.052 | **76.870** (1,7166) | −%1,51 | 80.491 |
| Plazmit pUTI89 | 114.230 | 26.931 | **26.665** (1,8675) | −%0,99 | 27.350 |
| SARS-CoV-2 | 29.829 | 7.192 | **7.131** (1,9125) | −%0,85 | 7.275 |
| Maya kromozom I | 230.218 | 51.818 | **51.596** (1,7929) | −%0,43 | 52.562 |
| Kivi kromozom 1 (bitki) | 6.999.598 | 1.371.329 | 1.371.398 (1,5674) | +%0,005 | 1.376.879 |
| İnsan kromozom 22 (GRCh38) | 37.237.030 | 6.826.049 | 6.825.982 (1,4665) | −%0,001 | 6.838.176 |

Kazanç gen yoğunluğuyla orantılı: bakterilerde %2,4–3,3, virüs ve plazmitte yaklaşık %1, mayada %0,4; bitki ve insan
kromozomunda sıfır. Hepsi açılıp özgün diziyle karşılaştırıldı. Veriler: nf-core/test-datasets (sabit kayıt);
ham satırlar `sonuclar/v014_olcum.txt`.

**Dış test (fare chr19, 58 M baz).** Geliştirme boyunca hiç kullanılmadı; VisionC 0.10.1 ile bir kez ölçüldü (seviye adları
o sürümün numaralarıyla: tablodaki -7 bugünkü -5'in karşılığı, -9 o sürümün en büyük ayarı (bugün yok); 0.10.1'in -1'i
sonradan kaldırılan bir hafif ayardır):

| Araç ve seviye | Bayt | bit/baz | Sıkıştırma | Açma | Bellek | Geri açma |
|---|---|---|---|---|---|---|
| VisionC -0 (2 bit) | 14.555.037 | 2,0000 | 0,2 s | 0,3 s | 58 MB | OK |
| VisionC 0.10.1 -1 | 12.331.686 | 1,6945 | 67 s | 70 s | 183 MB | OK |
| JARVIS3 -l 16 | 12.530.076 | 1,7218 | 40 s | — | 210 MB | — |
| **VisionC -7 (o sürümün varsayılanı; bugünkü -5)** | 11.734.030 | 1,6124 | 508 s | 454 s | 801 MB | OK |
| VisionC -9 | 11.719.722 | 1,6104 | 863 s | 854 s | 2.257 MB | OK |
| JARVIS3 -l 36 (en iyi seviyesi) | 11.745.341 | 1,6139 | 749 s | — | 5.417 MB | — |

Aynı kromozomun FASTA dosyası (62.648.412 bayt; 3,2 M N, bazların %39'u küçük harf maskeli) VisionC 0.10.1 -7 ile 11.955.739 bayta iniyor ve bayt bayt geri açılıyor (OK). VisionC süreleri 2 çekirdekli bir makinede yanında başka bir koşu varken ölçüldü (yaklaşık); JARVIS3 -l 36 tek başına koşturuldu (yanında koşu varken bellek sınırına takılıyordu).

Geliştirmede hiç görülmemiş bu veride bugünkü `-5`'in karşılığı ile JARVIS3 -l 36 arasındaki fark %0,10; hızlı uçta
(0.10.1'in -1'i ile -l 16) %1,6.

Seviye tablosunda aynı veri (açılıp doğrulandı; dosya boyları makineden bağımsızdır): `-2` 12.013.041 bayt (1,6507 bit/baz;
JARVIS3 -l 16'dan %4,1 küçük), `-4` 11.755.254 bayt (1,6153; JARVIS3 -l 36'dan %0,08 büyük).

**Bütün insan genomu (T2T-CHM13 v2.0).** 8 çekirdekli bir dizüstü bilgisayarda (WSL2, 20 GB), aynı diziyle
(3.117.292.120 baz). JARVIS3, HumanGenome tablosundaki tekrar üretilebilir en iyi sonucunun (Run56) betiğiyle, o tarihteki
sürümüyle ve aynı ön işlemeyle koşturuldu ve yayımlanan sonucunu tekrar üretti. VisionC satırları seviye tablosundan (0.15.2;
0.16 aynı dosyaları veriyor; hepsi açılıp özgün diziyle karşılaştırıldı):

| Araç ve seviye | Bayt | bit/baz | Sıkıştırma | Tepe bellek |
|---|---|---|---|---|
| VisionC -0 (2 bit) | 779.323.069 | 2,0000 | 11 s | 0,7 GiB |
| VisionC -1 | 636.067.490 | 1,6324 | 2,4 dk | 0,8 GiB |
| **VisionC -2 (varsayılan)** | **568.136.179** | **1,4580** | **6,4 dk** | **1,5 GiB** |
| VisionC -3 | 557.333.579 | 1,4303 | 86 dk | 3,3 GiB |
| VisionC -4 | 548.239.825 | 1,4070 | 183 dk | 3,5 GiB |
| VisionC -5, küçük düzen (`-H 24 -K 25 -T 24`; 0.15.2'nin kendiliğinden seçtiği) | 546.494.519 | 1,4025 | 337 dk | 3,6 GiB |
| **VisionC -5 (0.16'da kendiliğinden; `-M 13700000000` ile aynı dosya)** | **542.468.480** | **1,3922** | **358 dk** | **10,5 GiB** |
| JARVIS3 (Run56 ayarı; yayımlanan 539.129.963 bayt) | 539.137.262 | 1,3836 | 413 dk | 13,8 GiB |

Bütün genomda en küçük dosyayı JARVIS3 veriyor: VisionC `-5`'ten %0,62, `-4`'ten %1,7, `-2`'den %5,4 küçük. `-5`'in tepe
belleği 10,5 GiB (13,7 GB bütçe düzeni; dizi bellekte 2 bit/baz tutulduğu için bütçenin altında kalıyor). Süreler yaklaşık
ve araçlar arası kıyas için uygun değil: makinede tarayıcı ve başka programlar açıktı, JARVIS3 ayrı bir günde ölçüldü; eş
koşullu bir süre ölçümü planlı. Büyük genomda `-5`'in oranı belleğe bağlı: büyük düzen dosyayı %0,74 küçültüyor
(küçük düzenle JARVIS3'ten %1,37 büyük); kromozom 21'de 4 GB yalnız %0,05 kazandırıyor. Daha da büyük bir bütçe (`-M 16G`,
gerçek 13,0 GiB) dosyayı küçültmedi, büyüttü (543.237.623 bayt): belleğin tablolara nasıl dağıldığı toplamından önemli. Fark
kromozomlara düzgün dağılıyor (0.13 ölçümünde çoğunda %0,4–0,9; chr20, chr22 ve chrY'de VisionC'nin dosyası küçük;
`sonuclar/t2t_kit_sonuc.txt`).

0.14 bu farkı kapatmak için tekrar adaylarını bulan tohum dizinini büyüttü (13 bazlık tohum, 2^26 kova; dizin genomun %2'si
yerine %34'ünü görüyor) ve yerini uzun tekrar dizininden (20 bazlık tohum) aldı. Kromozom 1 ve 2 üzerinde kurulan ölçek
modeli %0,8 kazanç öngörmüştü. Bütün genomda ölçülen: ilk ~1,4 milyar bazda kazanç (kromozom 1'de %0,36, kromozom 2'de %0,41;
ölçek modeliyle aynı), sonra giderek büyüyen kayıp (genomun son 200 milyon bazında %0,38); toplamda yalnız %0,04 küçük dosya ve
%26 daha uzun süre (542.246.478 bayt, 431 dk). Bu yüzden 0.14.1 dizini yeniden eski kurala döndürdü. Ölçek modelleri
genomun ikinci yarısındaki birikimli etkiyi göstermiyor; tablo ve dizin kuralları bundan sonra bütün genomda ölçülerek değiştirilir (`sonuclar/v014_olcum.txt`).
0.15.1'den beri 268 M bazdan büyük dizide `-M` verilmezse tablolar için baz başına ~0,75 bayt ayrılıyor (0.16'dan beri `-5`'te
bütçe baz başına ~4,4 bayt); 0.15.2 diziyi bellekte 2 bit/baz tutuyor. Bu ikisiyle `-3` genomda %1,4 küçüldü (565.259.538 → 557.333.579 bayt).

Ana modelin o zamanki en hızlı ayarı (0.11–0.12'nin -3'ü; bugün yok) bütün genomun 3,16 GB'lık FASTA dosyasını 27 dakikada
617.785.699 bayta (1,585 bit/baz) sıkıştırdı ve bayt bayt geri açtı; NAF'ın en yüksek seviyesinin (--level 22) dosyasından %6,3 küçük.
`-0` aynı dosyayı 11 saniyede 804.464.920 bayta (2,065 bit/baz: 779 MB baz + 25 MB ham saklanan maske, N bölgeleri ve
başlıklar) paketliyor, 13 saniyede bayt bayt geri açıyor.

Ham ölçümler: `sonuclar/` (`kiyas.csv`, `pareto.html`, `seviye_tablosu_v0152.txt`, `dis_test_mm_chr19.txt`,
`t2t_ilk_olcum.txt`, `t2t_kit_sonuc.txt`, `seviye0_olcum.txt`, `seviye12_olcum.txt`, `v013_olcum.txt`, `v014_olcum.txt`).

### Bütün genom: VisionC + sinir ağı (`rekor/`)

VisionC'nin modelini taban alan ayrı bir araç, 9,9 milyon parametreli bir karıştırıcı ağla T2T-CHM13'ü **522.075.864 bayta**
(1,3398 bit/baz, ağırlıklar dahil) sıkıştırdı: JARVIS3'ün tablodaki en iyi sonucundan %2,99, VisionC `-5`'ten %3,8 küçük.
Açma ayrı bir makinede doğrulandı (fark 0; 8 çekirdekte 47,8 saat). Ayrıntılar ve dosyalar: `rekor/README.md`.

## Derleme

```
gcc -O3 -march=native -o visionc kod/visionc.c
```

clang da olur. `-march=native` yalnız hız içindir; çıktı dosyası derleme seçeneklerinden etkilenmez. Linux x86-64'te,
ayrıca ARM64, büyük-endian s390x ve 32 bit x86/ARM için çapraz derlenip öykünücüde sınandı. Windows'ta WSL ile çalışır;
Windows'un kendi derleyicileriyle ve macOS'ta sınanmadı.

## Kullanım

```
visionc c [seçenekler] girdi cikti.vc     sıkıştır
visionc d cikti.vc geri                   aç (özet tutmazsa hata verir ve dosya yazmaz)
```

| Seçenek | Anlamı |
|---|---|
| `-0` … `-5` | Hız/oran seviyesi, varsayılan `-2`. `-0` desen aramadan 2 bit/baz, disk hızında (N, maske, başlıklar korunur); `-1` hızlı çekirdek, yalnız bağlam modelleri (kromozom 21: ~2 s, ~40 MB); `-2` varsayılan: hızlı çekirdek + tekrar işaretçileri (~6 s, ~120 MB); `-3` ana modelin hafif ayarı, kodon modeli dahil (~70 s, ~160 MB); `-4` (~160 s, ~620 MB); `-5` en iyi oran (~260 s, ~750 MB; bütün insan genomunda ~6 saat, ~10,5 GiB). |
| `-M bütçe` | Bellek bütçesi (`13.7G`, `14000M` ya da bayt; G ve M ikili birimlerdir: 1G = 2^30 bayt). Tablo boyları bütçeye sığacak en büyük değerlere çıkarılır; bütçe dizinin kendisini ve bütün tabloları kapsar (tohum dizini büyütülmez). Verilmezse tablolar dizi boyuna göre seçilir; 268 M bazdan büyük dizide tablolar için baz başına ~0,75 bayt ayrılır (`-5`'te bütçe baz başına ~4,4 bayt: bütün insan genomunda gerçek bellek ~10,5 GiB; makinede bu kadar bellek yoksa `-M` ile küçültün). `-1` ve `-2`'de tablolar sabittir; bütçe yetmezse hata verir. |
| `-q` | Sessiz: yalnız tek satır sonuç (`SONUC ...`). |
| `-H` / `-K` / `-T` | Bağlam tabloları / k=20 dizini / eşleşme tablosu bit sayısı (varsayılan: dizi boyuna göre, en çok 22). |

Sınırlar: girdi en fazla ~4,29 GB. Dizinin tamamı bellekte 2 bit/baz tutulur: baz başına ~0,25 bayt (`-0`, `-1`), ana
modelde ve `-2`'de ~0,5 bayt + tablolar (bütün insan genomu: `-0` 0,7 GiB, `-2` 1,5 GiB, `-3` 3,3 GiB, `-4` 3,5 GiB, `-5` 10,5 GiB).

## Nasıl çalışır

Bit düzeyinde bağlam karıştırma (context mixing). Her baz iki ikili karara bölünür; her karar için olasılık şu
kaynaklardan gelir:

- 1'den 24'e 12 bağlam derecesi (karma tablolarda sayaçlar),
- uzun tekrarları izleyen işaretçi kümeleri: ileri ve ters tümleyen yönde, k=12 ve k=20 tohum dizinleriyle bulunur,
  küçük ekleme/silmelerde yeniden hizalanır,
- hızlı uyarlanan yerel bileşim modelleri.

Bu tahminler üç karıştırıcıda birleşir. Karıştırıcılar ağırlık kümesini "rejime" göre seçer: modelin yakın geçmişteki
hata düzeyi, yerel GC oranı, eşleşme durumu. Sonra üç aşamalı bir olasılık düzeltmesinden (SSE) geçer ve 32 bit
aritmetik kodlayıcıyla yazılır. Küçük bir düzeltme tablosu, tekrar kümesinin en olası bazına, ona ne kadar
güvendiğine ve son iki baza göre gerçekte hangi bazın geldiğini öğrenir; karıştırıcılara iki ek girdi verir. Kodda ayrıca
küçük bir düzeltici sinir ağı var (`DNACM_NN=1`); yayımlanan seviyelerde kapalı.

**Kodon modeli.** Protein kodlayan dizide bir bazın istatistiği kodondaki konumuna ve genin hangi zincirde olduğuna
bağlıdır. Model yedi hipotezi yarıştırır (üç okuma çerçevesi × iki zincir + "kodlamıyor"): her hipotez için son bazların o
hipotezle ne kadar ucuza kodlanacağını izler, en ucuzunu o bazın sınıfı sayar. Sınıfa ve son 2, 3, 5 baza bağlı küçük tablolar
karıştırıcılara üç girdi verir. Her güncelleme karşı zincirin sınıfına ters tümleyen olarak da yazılır; böylece bir zincirdeki
genlerden öğrenilen, öteki zincirdeki genleri de tahmin eder. Gen sınırları ya da çerçeve dosyaya yazılmaz: açıcı aynı
izlemeyi kendisi yapar. Kodlamayan dizide girdiler etkisiz kalır.

**Büyük diziler.** Tekrar işaretçilerinin adayları iki tohum dizininden gelir: 12 bazlık tohumlar (her birinin son 16
konumu) ve uzun tekrarlar için 20 bazlık tohumlar. `-M` ile verilen bütçe (verilmezse 268 M bazdan büyük dizide baz başına
~0,75 bayt) bağlam tablolarına ve uzun tekrar dizinine dağıtılır; 12 bazlık dizin büyütülmez. Büyük dizinin bütün genomda kazandırmadığı ölçüldü (yukarıda); dizin boyları
deney için `DNACM_RK` ve `DNACM_R1B` ile elle seçilebilir ve başlığa yazılır.

**Seviyelerin geleceği.** 0.16'da altı seviye var. İki seviye üzerinde çalışılıyor: `-2` ile `-3` arasına bir ara seviye
(iki ayrı çekirdeğin arasında süre 10 kattan fazla atlıyor; bugünkü ayarlarla arayı dolduran bir ayar bulunmadı) ve süreye
bakmayan bir sınır seviyesi (0.15'te birkaç ayarı deneyip en küçüğünü yazan `-7` vardı; yeniden tasarlanacak).

**Hızlı çekirdek (`-1`, `-2`).** Ana modelden ayrı, yalın bir model. `-1` üç bağlam derecesi (kromozom boyunda 1, 6 ve
11; yuva başına 8 bayt) ve küçük bir karıştırıcı; karıştırıcı ağırlıklarını bağlamın kaç kez görüldüğüne göre seçer. `-2`
dört bağlam derecesi (1, 4, 8, 11) kullanır ve tekrar işaretçileri ekler: her 12 bazlık tohumun son konumu bir dizinde
tutulur, aday son 32 bazın bit maskesiyle doğrulanır, ileri ve ters tümleyen yönde en çok altı işaretçi izlenir. Her işaretçinin güvenilirliği, son isabet/ıska geçmişiyle seçilen uyarlanır
bir tablodan okunur. Ayrıca küçük bir düzeltme tablosu, en iyi işaretçinin tahmin ettiği baza ve son iki baza göre
gerçekte hangi bazın geldiğini öğrenir (ıraksamış tekrarlardaki tipik değişimleri yakalar).

Bütün hesaplar sabit noktalıdır; log2, 2^x, bölme ve sıkıştırma eğrileri tamsayı algoritmalarıyla kurulmuş
tablolardır. Bu yüzden sonuç her yerde aynıdır.

Dosya biçiminin ve modelin tam tanımı: `kod/BICIM.md` ve `kod/visionc.c`.

## Doğrulama

- **Taşınabilirlik matrisi** (`kod/test/tasinabilirlik.sh`): 12 derleme/mimari varyantı × 108 dosya; sıkıştırılmış
  dosyalar bayt bayt aynı ve hepsi doğru açılıyor. Son sonuç: `sonuclar/tasinabilirlik_v016.txt`.
- **Seviye tablosu** (`kit_tablo/`): 32 veri × seviyeler + bellek ızgarası, 201 ölçümün hepsi açılıp özgün diziyle
  karşılaştırıldı; bütün insan genomunun dosyaları iki farklı makinede bayt bayt aynı çıktı.
- **Bozuk ve rastgele girdi testi** (`kod/test/bulanik.py`): UBSan + ASan derlemesiyle rastgele FASTA/ikili dosyalar,
  rastgele seçenekler ve bozulmuş .vc dosyaları; hata 0.

## Depo düzeni

| Yol | İçerik |
|---|---|
| `kod/visionc.c` | Programın tamamı |
| `kod/BICIM.md` | Dosya biçimi (VSC7) |
| `kod/test/` | Taşınabilirlik matrisi, bozuk girdi testi, test girdisi üreteci |
| `kod/kiyas.py`, `kod/pareto.py`, `kod/jarvis3_kur.sh` | Başka araçlarla karşılaştırma, Pareto sayfası, JARVIS3'ü sabit sürümüyle kurma |
| `kod/veri_indir.sh`, `kod/veri_ek_indir.sh`, `kod/prep.py` | Verileri sabit sürümleriyle indirip hazırlar (ek: sinek genomu, DNAcorpus) |
| `kod/t2t_profil.py` | T2T kitinin bölge bölge kayıtlarından kromozom başına karşılaştırma |
| `kit_t2t/` | Bütün insan genomunda JARVIS3 ile aynı bellek bütçesinde karşılaştırma kiti (Windows + WSL2; 0.14 sürümüyle) |
| `kit_tablo/` | Seviye tablosu kiti (Windows + WSL2): bütün seviyeler, bütün veriler ve bütün insan genomu, bellek ızgarası (`SEVIYE_TABLOSU.bat`); bütün genomda en iyi oran seviyesi (`GENOM_SEVIYE5.bat`) |
| `sonuclar/` | Ham ölçümler (`kiyas.csv`), Pareto sayfası, seviye tablosu, dış test, T2T ölçümü, taşınabilirlik matrisi |
| `rekor/` | Bütün genom sonucu: VisionC + sinir ağı (ağırlıklar, açıcı kaynağı, sha256; sıkıştırılmış dosya GitHub sürüm ekinde) |
| `veri/MANIFEST.md` | Veri setlerinin kaynakları ve özetleri (veriler depoda yok) |

## Teşekkür

VisionC sıfırdan yazıldı, ama boşlukta doğmadı. JARVIS2, JARVIS3 ve GeCo3 (cobilab, Aveiro Üniversitesi), cmix ve paq ailesi,
NAF, zstd ve xz gibi açık kaynak sıkıştırıcıların yayımlanmış yöntemleri ve kodları incelendi. Nerede kazandıkları ve nerede
darboğaza girdikleri ölçüldü; çıkan dersler VisionC'nin tasarımına yansıdı. Karşılaştırmaların ölçütü olan HumanGenome
tablosu da cobilab'ın emeği.

## Lisans

MIT. Bkz. `LICENSE`.
