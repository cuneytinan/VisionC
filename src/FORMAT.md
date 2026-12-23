# VisionC dosya biçimi VSC7 (1.0 adayı)

Bütün sayılar küçük-endian. `vu` = işaretsiz LEB128 (7 bit/bayt, düşük bitler önce, en çok 10 bayt).
`zz` = işaretli tamsayının zigzag'li `vu`'su (0, −1, 1, −2 … → 0, 1, 2, 3 …).

## 1. Başlık

| Alan | Tür | Açıklama |
|---|---|---|
| imza | 4 bayt | `VSC7` |
| biçim | u8 | 3 = 2 bit DNA akışı; 4 = hızlı çekirdek; 6 = ana model, ayrıca kip 1 ve kip 2 (aşağıda); 7 = ana model + doğrulamalı aday ve tohum deseni (0.17). Başka değer geçersiz |
| kip | u8 | 0 = FASTA/DNA ayrıştırma, 1 = ham (genel metin modeli), 2 = sakla (sıkıştırılmamış) |
| boy | vu | özgün dosyanın bayt sayısı (< 2^32 − 16) |
| özet | u64 | özgün dosyanın FNV-1a 64 özeti (başlangıç 0xcbf29ce484222325, çarpan 0x100000001b3) |

**Biçim.** DNA akışının hangi kodlayıcıyla yazıldığını söyler: 3 = seviye 0 (bayrak b3), 4 = seviye 1, 2 ve 3 (bayrak b4), 6 = ana
model (seviye 4 ve 5; 0.17'nin kaldırılan 3'ü de), metin kipi (kip 1), sakla kipi (kip 2) ve baz içermeyen dosya; 7 = ana model + doğrulamalı aday (0.17'den
beri ana modelin seviyelerinde, n ≥ 2^20 bazda; daha kısa dizide biçim 6 yazılır ve dosya 0.16'nınkiyle aynıdır). 0, 1, 2 ve 5 geliştirme
sürümlerinde kullanıldı; açıcı bunları reddeder ve ileride yeniden kullanılmazlar. 0.18'in açıcısı 0.16 ve 0.17'nin bütün dosyalarını
açar; 0.16 biçim 7'yi ve biçim 4'ün kimlik 3 ve 4'ünü, 0.17 biçim 4'ün kimlik 5 ve 6'sını (0.18'den, seviye 3) tanımaz.

**kip 2:** ardından özgün dosyanın `boy` baytı.
**kip 1:** ardından bütün dosya, metin modeliyle (§4) tek akış olarak, dosya sonuna kadar.
**kip 0:**

| Alan | Tür | Açıklama |
|---|---|---|
| bayrak | u8 | b0 = son satırın satır sonu var; b1 = temel satır sonu CRLF; b2 = model ayarları `-5`'in ayarı (kısa yazım; 0.15'te `-6`, 0.16'ya kadar komut satırının varsayılanıydı); b3 = 2 bit DNA akışı (yalnız biçim 3, b2 = 0); b4 = hızlı çekirdek (yalnız biçim 4, b2 = b3 = 0); b5 = düzeltici ağ açık (yalnız biçim 6 ya da 7 ve b2 = 1) |
| n | vu | DNA akışındaki baz sayısı (ACGT/acgt) |
| hızlı çekirdek | | yalnız n > 0 ve b4 = 1 ise: kimlik (u8, 0…6); kimlik 0, 4 ve 6 ise açık ayar alanları; kimlik 3 ve 4 ise ardından tohum deseni; kimlik 5 ve 6 ise güçlü çekirdeğin alanları (aşağıda). Bu durumda sonraki dört satır yoktur |
| tablolar | 4 × u8 | yalnız n > 0, b3 = 0 ve b4 = 0 ise: HBH, K2B, MTB, R1B (tablo bit sayıları) |
| tohum deseni | u8 [+ u32] | yalnız biçim 7 ve n > 0 ise, R1B'den hemen sonra (b2 = 1 iken de): SPW (açıklık); SPW > 0 ise ardından SPM (u32). Aşağıda |
| model ayarları | | yalnız n > 0, b2 = 0, b3 = 0 ve b4 = 0 ise: ağaç türü (`c`/`z`), ağaç sırası (4 × 2 bit), ir, model bayrakları (b0 tekrar kümeleri, b1 SSE, b2 indel, b3 ağ, b4 değiştirme), K2, K2S, MX, NLIM, NH, RK, S11, PA4, PB4 (u8), RMAX (vu), RG, RBETA, RLIM, IND_T, LWINIT, LR, LR2, NLR (8 × zz) |
| rejim alanları | | yalnız n > 0, b2 = 0, b3 = 0 ve b4 = 0 ise, model ayarlarının ardından: YER (u8), OZ (vu, ≤ 2047), YR (5 × u8), HAR, HAR2, GCR (u8), HAE[3], HAE2[3], GCE[3] (9 × vu) |
| doğrulama alanları | | yalnız biçim 7, n > 0 ve b2 = 0 ise, rejim alanlarının ardından: DGVT (u8, eşik 1…32), DGNT (u8, 0…8), DGM0 (u8, 0…32), DGGAM (zz, Q16, 0…4·65536), DGLMAX (zz, Q16, LMIN…0) |
| 4 akış dizini | | sırayla başlıklar, düzen, istisnalar, maske: her biri ham boy (vu); ham boy > 0 ise sıkışık boy (vu) |

**2 bit DNA akışı (b3 = 1, seviye 0).** Model alanları yoktur. Dört akış ham saklanır: sıkışık boy = ham boy ve akışın
baytları olduğu gibi. Akışlardan sonra dosyanın kalanı tam olarak ⌈n/4⌉ bayttır: her bayt 4 baz taşır, ilk baz en üst iki
bitte (A = 0, C = 1, G = 2, T = 3); son bayttaki kullanılmayan bitler 0'dır (açıcı başka değeri bozuk sayar). DNA olmayan
dosyalar seviye 0'da kip 2 ile (olduğu gibi) saklanır.

**Hızlı çekirdek (b4 = 1, seviye 1, 2 ve 3).** Ana modelden ayrı, yalın bir DNA modeli; dört akış ana modeldeki gibi metin
modeliyle (§4) sıkıştırılır, DNA akışı dosya sonuna kadar sürer. `kimlik` 1 ya da 2 ise ayarlar o seviyenin varsayılanıdır
ve tablo boyları n'den türetilir: lg = 2^lg ≥ n olan en küçük tamsayı (0…40); üst derece = ⌊(lg + 1) / 2⌋ + 1, 6…11 arasına
kırpılır (u); dizin biti IB = lg + 1, 16…24 arasına kırpılır; karma tablo biti HB = IB. Ortak ayarlar: RK 12, DW 16, DT 9,
ters-tümleyen açık, ağaç 2, LIM 15, CL 24, SMR 6. Kimlik 1: üç bağlam modeli, dereceler 1, ⌊(1 + u) / 2⌋, u; işaretçi yok,
düzeltme tablosu yok, VT 22, MSH 15. Kimlik 2: dört bağlam modeli, dereceler 1, 1 + ⌊3(u − 1) / 10⌋, 1 + ⌊7(u − 1) / 10⌋, u;
6 işaretçi, düzeltme tablosu açık, VT 24, MSH 16. (Büyük dizide u = 11: kimlik 1 → 1, 6, 11; kimlik 2 → 1, 4, 8, 11.)
Bu kural biçim 4'ün parçasıdır. `kimlik` 3, kimlik 2'nin ayarlarıdır + tohum deseni; `kimlik` 4, kimlik 0'ın açık alanlarıdır +
tohum deseni (ikisi de 0.17'den; desen aşağıda). `kimlik` 0 ise ayarlar açık yazılır:

| Alan | Tür | Sınır |
|---|---|---|
| model sayısı | u8 | 1…4 |
| dereceler | model başına u8 | 1…32 (derece ≤ 12: doğrudan tablo, 4^derece yuva; büyükse karma tablo, 2^HB yuva) |
| HB, NP, RK, IB | 4 × u8 | karma tablo biti ve dizin biti 12…tavan (tavan = lg + 3, 16…30 arasına kırpılır); işaretçi sayısı 0…8; tohum boyu 8…32; 2·RK ≥ IB (eşitse dizin doğrudan, değilse karma) |
| VT, DW, DT | 3 × u8 | doğrulama eşiği 1…32; düşürme penceresi 1…32; düşürme eşiği 0…DW |
| bayraklar | u8 | b0 ters-tümleyen, b1 düzeltme tablosu, b2–b3 ağaç (0, 1, 2) |
| LIM, CL, MSH, SMR | u8, u16 (büyük-endian), u8, u8 | sayaç sınırı 1…15; olasılık kırpması 0…2047; karıştırıcı kayması 8…24; isabet tablosu kayması 1…12 |

Model (tam tanım: `visionc.c`, `hk_calis`; bütün hesaplar tamsayı, kaydırmalar aritmetik):

- **Baz → iki bit.** Ağaç 0: ilk bit {A,T} = 0 / {C,G} = 1, ikinci bit kod >> 1; ağaç 1: kodun üst ve alt biti; ağaç 2: ilk
  bit kod & 1 ({A,G} = 0 / {C,T} = 1), ikinci bit kod >> 1. Her baz iki ikili kararla kodlanır: düğüm 0 (ilk bit), düğüm
  1 + ilk bit (ikinci bit).
- **Yuva (8 bayt).** Üç düğüm için 16'şar bit: olasılık (12 bit) << 4 | sayaç (4 bit), başlangıç 2048 ve 0; + 16 bit denetim.
  Güncelleme: bit 1 ise p += ((4095 − p) · RT[sayaç]) >> 16, 0 ise p −= (p · RT[sayaç] + 65535) >> 16; RT[n] = ⌊655360 /
  (10n + 16)⌋; p, [CL, 4095 − CL] aralığına kırpılır; sayaç LIM'e kadar artar.
- **Bağlam modeli.** Doğrudan tabloda dizin = son k baz (en yeni baz en düşük iki bitte). Karma tabloda h = karma(en yeni
  bazdan önceki k − 1 baz, k) (ana modelin karma işlevi); grup = h'nin en üst HB − 2 biti; yuva = 4 · grup + en yeni baz;
  denetim = ((h >> 8) & 0xFFFF) | 1; denetimi tutmayan yuva sıfırlanıp sahiplenilir.
- **İşaretçiler (NP > 0).** Her bazdan sonra, i ≥ 48 ise: son RK bazın tohumu ve ters-tümleyeninin tohumu için dizinin
  o gözü bir sonraki adımda okunur (ileri tohumun gözüne aynı anda i yazılır), okunan aday ondan sonraki adımda son 32
  bazın eşleşme maskesiyle doğrulanır; en az VT eşleşme varsa işaretçi kurulur (maske isabet geçmişinin ilk değeridir).
  Kuruluşta aynı konum ve yönde işaretçi varsa atlanır; yer yoksa puanı (geçmişteki isabet sayısı) daha düşük olan en
  zayıf işaretçinin yerine geçer. İşaretçi her bazda bir konum ilerler (ters-tümleyende geriler), geçmişine isabet biti
  eklenir; son DW adımdaki isabeti DT'nin altına düşen ya da dizinin başına varan işaretçi bırakılır. İşaretçiler puana
  göre sıralı tutulur (her adımda tek kabarcık geçişi).
- **İsabet tabloları.** İşaretçinin durumu = düzey (0…7) × son 8 sonuç. Düzey: kesintisiz isabet ≥ 24 ise 3 (24–31),
  4 (32–63), 5 (64–127), 6 (128–255), 7 (≥ 256); değilse geçmişin 8.–23. bitlerindeki isabet sayısına göre 0 (≤ 8),
  1 (9–12), 2 (13–15), 3 (16). İki tablo (ilk bit doğru; ilk bit doğruyken ikinci bit doğru), 16 bit olasılık, başlangıç
  ⌊65535 · (2c + 10) / 27⌋ ve ⌊65535 · (6c + 3) / (4c + 20)⌋ (c = son 8 sonuçtaki isabet sayısı), güncelleme 2^−SMR.
- **Düzeltme tablosu.** Bağlam = (en iyi işaretçinin tahmin ettiği baz ya da "yok") × düzeyi × son 2 baz; düğüm başına
  16 bit olasılık, başlangıç 32768, güncelleme 2^−5.
- **Karıştırıcı.** Girdiler (Q8): her modelin ST16[olasılık], düzeltme tablosunun ST16'sı, her işaretçi için ± ST16[isabet
  olasılığı] (ikinci düğümde yalnız ilk biti tutan işaretçiler), sabit 256. Olasılık = SQT(Σ ağırlık · girdi >> 16),
  [32, 65503] aralığına kırpılır. Ağırlıklar Q16, başlangıç: model 26000, düzeltme tablosu 16000, en iyi işaretçi 30000,
  ötekiler 15000, sabit 0; güncelleme ağırlık += (girdi · hata + 2^(MSH−1)) >> MSH, ±2^24'e doyar. Ağırlık kümesi: etkin
  işaretçi varsa min(sayı, 3) × en iyi işaretçinin düzeyi, ikinci düğümde ayrıca "ilk bit en iyi işaretçiyle tuttu mu";
  yoksa en yüksek dereceli modelin o düğümdeki sayacı (işaretçili ayarda >> 1).
- **Kodlayıcı** ana modelle aynıdır (32 bit; bitişte en çok 1 bayt; açıcı eksik baytları 0 okur).
- **Tohum deseni (kimlik 3 ve 4).** Açık alanlardan (kimlik 4) ya da kimlik 2'nin ayarlarından (kimlik 3) sonra: açıklık (u8,
  8…32) ve maske (u32, küçük uçlu). Koşullar: maskenin 0. ve (açıklık − 1). biti 1, açıklık ve üstü bitler 0, 1 sayısı = RK (≤ 31),
  NP > 0. Dizinin anahtarı son açıklık kadar bazdan, maskede biti 1 olan uzaklıklardaki bazlarla toplanır (uzaklık 0 en düşük iki
  bitte); 2·RK ≤ IB ise doğrudan, değilse karma(anahtar, RK) >> (64 − IB). Ters-tümleyen adayın hizası b0 = pr − açıklık − 2
  (bitişik tohumda pr − RK − 2). Gerisi (32 bazlık sınama, VT) aynıdır.

**Güçlü hızlı çekirdek (kimlik 5 ve 6; 0.18'den, seviye 3).** Hızlı çekirdeğin aynı bağlam modelleri, işaretçileri, isabet
tabloları, düzeltme tablosu ve kodlayıcısı; üstüne çok yuvalı dizin ve EK baytındaki bileşenler. Alanlar:

- `kimlik` 5: ayarlar kimlik 2'ninkidir, şu farklarla: 8 işaretçi, kova başına 4 yuva (S = 4), SSE bağlamı 6 baz (SSEB = 6),
  IB = lg − 1 (16…24 arasına kırpılır), HB = IB. Ardından EK (u8) ve tohum deseni: açıklık (u8; 0 = bitişik tohum, maske
  yazılmaz), açıklık > 0 ise maske (u32, küçük uçlu; koşulları kimlik 3 ve 4'teki gibi).
- `kimlik` 6: kimlik 0'ın açık alanları (aynı sıra ve sınırlar), ardından S (u8, 1…16), SSEB (u8, 2…8), EK (u8), tohum deseni
  (kimlik 5'teki gibi).
- İkisinde de: NP 1…16; EK'nin b5–b7 bitleri 0. EK: b0 ikinci karıştırıcı, b1 SSE, b2 indel, b3 kodon modeli, b4 yerel bileşim.

Model farkları (tam tanım: `visionc.c`, `hk_calis_gx`):

- **Dizin.** Her göz S konum tutar: yeni konum başa yazılır, ötekiler bir kayar, en eskisi düşer. Okunan gözün S konumunun
  hepsi (ileri tohum ve ters-tümleyeni için ayrı ayrı) aday olarak 32 bazlık maskeyle doğrulanır. Dizin 4 · S · 2^IB bayttır.
- **İndel (b2).** Iskalayan işaretçinin son dört sonucunda en çok iki isabet varsa, konumu sırayla +1, −1, +2, −2 kaydırılmış
  hiza denenir: o hizada son 8 baz tam tutuyorsa ve aynı konum ve yönde başka işaretçi yoksa işaretçi oraya taşınır; geçmişi
  o hizadaki son 32 bazın eşleşme maskesi, koşusu maskenin sondaki kesintisiz isabet sayısı olur.
- **Girdi sırası.** Modeller, düzeltme tablosu, kodon modeli (3 girdi; b3), yerel bileşim (5 girdi; b4), sabit, işaretçiler.
  Kodon ve yerel girdilerin ilk ağırlığı 0'dır; ötekiler hızlı çekirdekteki gibi.
- **İkinci karıştırıcı (b0).** Aynı girdiler, ayrı ağırlıklar (başlangıç birinci karıştırıcınınki). Ağırlık kümesi: düğüm
  (3) × son baz (4) × hata sınıfı (4) × "etkin işaretçi var mı" (2). Hata sınıfı, kodlanan her ikili karardaki
  |bit · 65536 − p| değerinin üstel ortalamasından (2^−6, başlangıç 26214): < 9830 → 0, < 19660 → 1, < 26214 → 2, değilse 3.
  Karışık toplam iki karıştırıcının toplamlarının ortalamasıdır (aritmetik kaydırma); her karıştırıcı kendi olasılığıyla öğrenir.
- **SSE (b1).** İki tablo; her bağlamda 33 düğümlü (16 bit) parçalı doğrusal eğri, girdi karışık toplam (±2047'ye kırpılır, + 2048;
  üst 5 bit düğüm, alt 7 bit ağırlık w), başlangıç SQT((j − 16) · 128). Tablo 1'in bağlamı son SSEB baz × düğüm; tablo 2'nin
  bağlamı en iyi işaretçinin tahmini (ya da "yok") × düzeyi × min(etkin işaretçi, 3) × son baz × düğüm (ikinci düğümde ayrıca
  "ilk bit en iyi işaretçiyle tuttu mu"). Son olasılık = (2p + a1 + a2 + 2) >> 2, [32, 65503] aralığına kırpılır. Güncelleme: iki
  komşu düğümde d += ((hedef − d) · ağırlık) >> 13 (hedef 65535 ya da 0; ağırlıklar 128 − w ve w). SSE kapalıysa son olasılık p'dir.
- **Kodon modeli (b3).** Ana modelin kodon modelinin tabloları (dereceler 2, 3, 5; 7 sınıf; hipotez puanları), düğümleri bu
  çekirdeğin ikili ağacına göre. Farklar: sınıf, bir önceki bazdan önceki puanlarla seçilen hipotezden okunur; olasılık
  güncellemesi 2^−6'dır ve kırpılmaz; karşı zincirin sınıfına ters-tümleyen güncelleme ana modeldeki gibidir.
- **Yerel bileşim (b4).** Hızlı uyarlanan beş tablo (0. derece iki hızda: 2^−4 ve 2^−6; 1., 2. ve 3. derece: 2^−4, 2^−4, 2^−5),
  düğüm başına 16 bit, başlangıç 32768. Seviyeler bunu açmaz.

Seviyeler (`-0..-5`) yalnız bu alanları seçer; seviye numarası dosyaya yazılmaz, açıcının bilmesi gerekmez. `-0` 2 bit
akışıdır; `-1` ve `-2` hızlı çekirdektir (kimlik 1 ve 2; `-2` komut satırının varsayılanı; kimlik 3 ve 4'ü seviyeler yazmaz,
yalnız deney için `DNACM_HSP` ile seçilir); `-3` güçlü hızlı çekirdektir (kimlik 5; 0.18'den): EK = ikinci karıştırıcı + SSE +
indel; n ≥ 2^20 bazda tohum deseni ana modelin kuralıyla seçilir (2·c3 > c2 + c4 ise kodon deseni, değilse genel desen; daha kısa
dizide bitişik tohum); kodon modeli (b3) kodon deseni seçildiyse ya da n < 2^24 ise açılır. `-4` ve `-5` ana modeldir (düzeltme tablosu ve kodon
modeli açık; 0.17'den beri n ≥ 2^20 bazda doğrulamalı aday ve tohum deseniyle biçim 7): `-4` RMAX 32, S11 8; `-5` en iyi oran
(RMAX 64, S11 16). `-4` b2 = 0 ile tam ayar bloğunu yazar. 0.17'den 0.18'e: eski `-3` (ana modelin hafif ayarı: K2 0, MX 2, SSE
kapalı, ir 0, RMAX 16, S11 8, tablolar en çok 20 bit, doğrulama eşiği 20) kaldırıldı, yerine güçlü hızlı çekirdek geldi; `-4` ve
`-5` aynı (dosyalar bayt bayt aynı); eski `-3`'ün dosyaları açılır (ayarları başlıkta). 0.15'ten 0.16'ya: eski `-4` (RMAX 16, S11 8, K2 0) kaldırıldı, `-5` → `-4`, `-6` → `-5`; sınır seviyesi (`-7`: ilk 64 M bazı birkaç ayar
adayıyla sıkıştırıp en küçüğünü seçen kodlayıcı) kapalı, yeni tasarımını bekliyor. Biçim değişmedi; eski dosyalar açılır.
Tablo boyları (H, K, T) da kodlayıcının seçimidir: `-M` verilmezse dizi boyuna göre (en çok 20, 22 ya da 24 bit), 268 M
bazdan büyük dizide bütçe kendiliğinden: tablolar için baz başına ~0,75 bayt; `-5`'te bütçe baz başına 4,395 bayt
(bütün insan genomunda H=26 K=28 T=27). Tohum dizininin alanları (RK, R1B, S11) kodlayıcının seçimidir: seviyeler RK 12,
R1B ≤ 22 kullanır; 0.17'den beri `-5`, `-M` verilmezse 2^31 bazdan büyük dizide R1B 24 seçer (12 bazlık tohum doğrudan dizinde,
2^24 kova) ve bütçeyi dizinin büyümesi kadar artırır: bütün insan genomunda H=26 K=28 T=27 R1B=24, gerçek bellek ~11,3 GiB.
`-M` bütçesi dizini büyütmez (RK 13 ve R1B 26 bütün genomda kazandırmadı; elle `DNACM_RK`, `DNACM_R1B` ile seçilebilir).
2·RK ≤ R1B ise dizin doğrudan adreslidir.
Varsayılan model ayarları: `cift:ATCG`, ir 1, bütün bayraklar 1, K2 20, K2S 1, MX 3, NLIM 255, NH 32, RK 12, S11 16,
PA4 6, PB4 2, RMAX 64, RG 58982, RBETA 58982, RLIM 589824, IND_T 65536, LWINIT −435412, LR 67109, LR2 33554, NLR 201327.

**Varsayılan ayar (b2 = 1).** Yukarıdaki model ayarları + YER 2, OZ 2047, YR 4,6,4,4,5, HAR 6, HAR2 3, GCR 5, HAE = HAE2 =
9830, 19660, 26214, GCE = 21627, 27525, 34079 (eşikler Q16); düzeltici ağ (NN) bayrak b5'ten. b2 = 0 iken bütün ayarlar ve
rejim alanları açık yazılır. OZ'nin her biti bir model bileşenini açar (aşağıdaki tablo); kapalı bileşenin karıştırıcı
girdileri 0'dır. Biçim 7'de b2 = 1 iken doğrulama alanları: DGVT dizi boyundan (n < 2^24 → 16, n < 2^25 → 18, değilse 20),
DGNT 2, DGM0 20, DGGAM 19660, DGLMAX −65536; tohum deseni b2 = 1 iken de açık yazılır.

**Tohum deseni (biçim 7).** SPW = 0: kısa tohum dizininin anahtarı son RK bazdır (biçim 6'daki gibi). SPW > 0 (8…32): son SPW
bazdan, SPM'de biti 1 olan uzaklıklardaki bazlar (d. bit = şimdiki baza uzaklığı d olan baz), artan uzaklık sırasıyla (uzaklık 0
en düşük iki bitte) 2·RK bitlik anahtarda toplanır. Koşullar: SPM'nin 0. ve (SPW − 1). biti 1, SPW ve üstü bitler 0, 1 sayısı =
RK. 2·RK ≤ R1B ise kova = anahtar; değilse kova = karma(anahtar, 55) >> (64 − R1B) ve aday, kayıtlı pencerenin maskeli
konumlarında şimdiki pencereyle (ileri) ya da onun ters-tümleyeniyle (ters) eşitse kabul edilir. Ters zincir araması: son SPW
bazın ters-tümleyeninin anahtarı (aynı maske). İşaretçinin konumu: ileri e + 1, ters e − W (e: kayıtlı pencerenin son bazı;
W = SPW ya da RK).

**Doğrulamalı aday (biçim 7; iki tohum dizininin adayları).** m = son 32 bazla adayın hizalı 32 bazı arasındaki eşit baz sayısı
(ters zincirde tümleyen ve ters sıra). Hesaplanamıyorsa (dizinin başı, örtüşen ters kopya) aday doğrulanmadan, biçim 6'daki ilk
değerlerle eklenir. m < DGVT ise aday atılır. Yoksa isabet sayaçları nt = ⌊(32 − k)·DGNT / 4⌋, nh = ⌊(m − k)·DGNT / 4⌋ (k =
tohumun baz sayısı: RK ya da K2) ile başlar; ilk ağırlığın log2'si l0 = LWINIT, m > DGM0 ise min(LWINIT + (m − DGM0)·DGGAM,
DGLMAX). Küme doluyken (RMAX) değiştirme açıksa en küçük l'li işaretçi (eşitlikte ilki) l < l0 ise adayın yerine bırakılır,
değilse aday atılır.

**Kodlayıcının seçimi (biçimin parçası değil; açıcı başlıktakini uygular).** Doğrulama n < 2^20 bazda kapalıdır (biçim 6). `-4` ve
`-5`'te kısa yazımdaki kural (0.17'nin kaldırılan `-3`'ünde eşik 20). Desen: 2·c3 > c2 + c4 ise (c_d = "baz[i] = baz[i − d]" sayısı, bütün dizi) kodon
deseni `11011011011011011` (SPM 0x1B6DB, SPW 17; kodonun üçüncü konumunu atlar), değilse `1111011001101111` (0xF66F, 16).

**Düzeltme tablosu (OZ b9).** Tekrar kümelerinden (ileri ve ters) her biri için en olası baz s ve log2(o bazın ağırlığı /
öteki üç bazın ağırlığı) Q16 (küme boşsa s = 4, oran −40; tek baz doluysa +40); düzey = (oran >> 16) + 2, 0…7'ye kırpılır.
Oranı büyük olan küme (eşitlikte ileri) 1. tabloyu, öteki 2. tabloyu seçer: bağlam = (s × 8 + düzey) × 16 + son 2 baz; her
bağlamda düğüm başına 16 bit olasılık (başlangıç 32768, güncelleme 2^−5). Üç karıştırıcıya iki ek girdi: ST16[olasılık >> 4].

**Kodon modeli (OZ b10).** Protein kodlayan dizinin üçlü yapısını izler; bütün ayarları sabittir:
- **Sınıflar.** 0–2: ileri zincirde kodon konumu; 3–5: ters zincirde kodon konumu; 6: kodlamayan. Yedi hipotez q = 0…6:
  q < 6 ise i. bazın (i = 0'dan) sınıfı ⌊q/3⌋·3 + ((i mod 3) + (q mod 3)) mod 3; q = 6 ise sınıf 6.
- **Tablolar.** Üç derece k = 2, 3, 5; satır = (sınıf << 2k) + son k baz (en yeni baz en düşük bitlerde);
  düğüm başına 16 bit olasılık, başlangıç 32768. Güncelleme: p ← p + ((y ? 65535 : 0) − p) >> 6 (aritmetik kaydırma),
  sonra [32, 65503] aralığına kırpılır.
- **Her bazdan önce:** puanı en küçük hipotez seçilir (eşitlikte küçük numaralı); sınıfı s o bazın sınıfıdır. Üç karıştırıcıya
  üç ek girdi: ST16[p >> 4] (s sınıfının üç satırından, kodlanan düğümün olasılığı). Bu girdilerin ilk ağırlığı 0'dır
  (öteki girdilerinki 0,15).
- **Baz kodlandıktan sonra, bağlam ilerlemeden:** her hipotez için maliyet = kodlanan bazın yolundaki düğümlerde
  Σ L[p′ >> 4] (p′ = bit 1 ise p, değilse 65536 − p; tablo: 3. derece, hipotezin o bazdaki sınıfı; L[j] = 16·65536 −
  lg2(16j + 8), Q16; lg2 kaynak koddaki tamsayı log2'dir); puan ← puan + (maliyet − puan) >> 6; başlangıç puanı 2·65536.
  Ardından s sınıfının üç satırı kodlanan bazla güncellenir.
- **Bağlam ilerledikten sonra, karşı zincir güncellemesi:** her k için (i ≥ k ise) hedef sınıf: s = 6 ise 6; değilse
  (1 − ⌊s/3⌋)·3 + (2 − ((s mod 3) − k) mod 3) (mod sonucu 0…2); satır = (hedef << 2k) + son k bazın ters-tamamlayıcısı;
  simge = 3 − (i − k). baz; aynı güncelleme kuralı. Böylece bir zincirdeki genlerden öğrenilen, öteki zincirdeki genleri de tahmin eder.

| Alan | Anlamı |
|---|---|
| YER | karma bağlam tablolarında küme yolu: 1 = tek kova, uyuşmazlıkta üzerine yazılır; 2 = komşu iki kova (dizin ve dizin ^ 1), eşleşen yoksa kök sayacı küçük olan atılır (eşitlikte çift dizinli) |
| OZ b0 | yerel bileşim: 2^-YR[k] hızıyla uyarlanan 5 olasılık (0. derece iki hız, 1., 2., 3. derece), karıştırıcıya 5 ek girdi; YR[k] = 0 ise o girdi 0 |
| OZ b1 | 2. karıştırıcının ağırlık kümesi × uzun pencereli hata sınıfı (4) |
| OZ b2 | 1. karıştırıcının ağırlık kümesi × kısa pencereli hata sınıfı (4) |
| OZ b3 | 3. karıştırıcının ağırlık kümesi × yerel GC sınıfı (4) |
| OZ b4 | son katman karıştırıcısının ağırlık kümesi × uzun pencereli hata sınıfı |
| OZ b5 | 2. SSE bağlamı × uzun pencereli hata sınıfı |
| OZ b6 | 1. SSE bağlamı × kısa pencereli hata sınıfı × yerel GC sınıfı |
| OZ b7 | 2. SSE bağlamı × yerel GC sınıfı |
| OZ b8 | 3. SSE: bağlam son 7 baz; son olasılık (p + 2·a1 + 2·a2 + 2·a3) / 7 (kapalıyken (p + 2·a1 + 2·a2) / 5) |
| OZ b9 | düzeltme tablosu (yukarıda) |
| OZ b10 | kodon modeli (yukarıda) |

Hata ortalaması: kodlanan her bitte e ← e + ((|y·65536 − p| − e) >> HAR) (uzun) ve HAR2 (kısa), başlangıç 26214; sınıf =
eşiklerden (HAE, HAE2) küçük kaldığı ilk aralık. GC ortalaması: her bazda g ← g + ((C/G ise 65535, değilse 0) − g) >> GCR,
başlangıç 26870; sınıf GCE'ye göre. Sınıflar bazın başında hesaplanır ve o bazın bütün bitlerinde kullanılır. Bütün
kaydırmalar aritmetiktir. Tam tanım: `visionc.c`, `run` ve `kova_al`.

Başlıktan sonra boş olmayan akışların sıkışık verisi sırayla, ardından DNA akışı dosya sonuna kadar.
Açıcı başlıktaki her alanı sınır denetiminden geçirir; tutarsız dosya "bozuk" (çıkış 1) sayılır.

## 2. Satırlar (kip 0)

Dosya `\n` ile satırlara bölünür; `\n`'den hemen önceki `\r` satır sonuna aittir (başka yerdeki `\r` içeriktir).
Dosya `\n` ile bitmiyorsa son satırın satır sonu yoktur (bayrak b0 = 0). `>` ile başlayan satır **metin satırıdır**;
diğerleri (boş satırlar dahil) **dizi satırıdır**. Dizi satırlarının baytlarına **kalıntı** denir.

## 3. Akışlar (ham biçimleri; her biri §4 metin modeliyle ayrı sıkıştırılır)

- **başlıklar:** her metin satırının `>`'dan sonraki içeriği + `\n`, dosyadaki sırayla.
- **düzen:** `vu T` (metin satırı sayısı); ardından T + 1 blok (ilk metin satırından önceki dizi satırları, sonra her metin
  satırından sonrakiler). Her blok: `vu koşu sayısı`, her koşu `vu satır uzunluğu, vu (tekrar − 1)`: satır uzunluklarının
  koşu uzunluğu kodlaması. Ardından `vu sapma sayısı` ve sapmaların satır sıra numaraları (artan, ilk değer 0'dan, sonra
  farklar). Sapma: satır sonu türü (LF/CRLF) bayrak b1'den farklı olan satır. Satır sırası metin + dizi satırlarını sayar.
- **istisnalar:** ACGT/acgt olmayan kalıntı baytlarının koşuları: `vu boşluk` (önceki koşunun sonundan bu yana kalıntı
  sayısı), `u8 bayt`, `vu (uzunluk − 1)`. Konumlar bütün kalıntılar üzerinde sayılır.
- **maske:** DNA bazlarının (yalnız ACGT/acgt) büyük/küçük harf koşuları, büyük harfle başlayarak sırayla
  (ilk koşu 0 olabilir). Son koşu yazılmaz (dizinin sonuna kadar sürer); akış boşsa her şey büyük harf.
- **DNA:** n baz, 2 bitlik kodlar A=0 C=1 G=2 T=3, VisionC DNA modeliyle (`visionc.c`, `run`; b4 = 1 ise `hk_calis`) kodlanır.

Geri kurma: bloklar ve metin satırları sırayla yazılır; her dizi satırı için düzen uzunluğu kadar kalıntı: kalıntı bir
istisna koşusundaysa o bayt, değilse sıradaki baz (maskeye göre büyük ya da küçük). Satır sonu: son satırda b0 = 0 ise
yok; değilse b1 ve sapma listesine göre `\n` ya da `\r\n`. Açıcı bütün akışların tam tüketildiğini, sayıların tuttuğunu
ve sonunda özetin aynı olduğunu denetler; tutmazsa çıktı yazılmaz (çıkış 2). Çıktı önce `<hedef>.vctmp`'ye yazılır,
başarıda adı değiştirilir.

## 4. Metin modeli

Bayt düzeyinde, bit bit (en anlamlı bit önce) bağlam karıştırma; bütün hesaplar tamsayı:
0, 1, 2, 3, 4, 6 baytlık bağlamlar (karma tablolar, 2^bit giriş; bit = log2(2 × ham boy), 10..22 arası), sayaç sınırı 30,
karıştırıcı ağırlıkları bayttaki bit önekiyle (256) seçilir, öğrenme hızı 0,015; SSE (256 × 33), son olasılık
(p + 3·SSE) / 4. Aritmetik kodlayıcı DNA akışıyla aynı (32 bit; bitişte en çok 1 bayt; açıcı eksik baytları 0 okur).

## 5. Denetim

- `src/test/portability.sh`: 12 derleme/mimari varyantı × 192 dosya (12 girdi × `-5`, `-0`, `-1`, `-2` ve `-3`; 44 ayar kümesi × 3 girdi: seviyeler, `-M` bütçesi, hızlı çekirdeğin ve güçlü hızlı çekirdeğin açık ayarları, model bileşenleri kapalı ayarlar, doğrulama alanları, tohum desenleri); bütün dosyalar referansla bayt bayt aynı olmalı ve her varyant referans dosyaları doğru açmalı.
- `src/test/fuzz.py`: rastgele FASTA/ikili dosyaların gidiş-dönüşü ve bozulmuş .vc dosyaları (temizleyicili derleme).
