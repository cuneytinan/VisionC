/* visionc.c — VisionC 1.0: a lossless compressor for DNA sequences. One file, no dependencies, integer arithmetic only.
 * Build: gcc -O3 -march=native -o visionc visionc.c      Usage: ./visionc --help      File format: src/FORMAT.md
 * The comments in the code are in Turkish.
 *
 * VisionC: DNA dizileri için kayıpsız sıkıştırıcı.
 *
 * Girdi: FASTA (çok kayıtlı; başlıklar, her satır boyu, büyük/küçük harf, N ve IUPAC harfleri, CRLF, boş satırlar,
 * son satır sonunun olup olmaması) ya da düz dizi. Her bayt aynen geri gelir; dosyanın FNV-1a 64 özeti dosyada saklanır,
 * açılan içerik tutmazsa çıktı yazılmaz. DNA olmayan dosyalar (protein, ikili) genel metin modeliyle sıkıştırılır.
 *
 * DNA modeli: her baz en fazla 3 evet/hayır kararına bölünür (cift:ATCG ağacı); her kararın olasılığını 12 bağlam
 * derecesi (1..24 önceki baz), ileri ve ters-tamamlayıcı eşleşme modelleri, hataya toleranslı çoklu işaretçili tekrar
 * kümeleri (indel toleranslı) tahmin eder; üç karıştırıcı + ikinci katman, gizli katmanlı düzeltici ağ ve SSE birleştirir;
 * 32 bit aritmetik kodlayıcı kesirli bit harcar. Başlıklar, satır düzeni, istisnalar ve harf maskesi ayrı akışlardır.
 * Seviye 0 desen aramadan 2 bit/baz paketler; seviye 1 ve 2 ayrı, yalın bir modeldir ("hızlı çekirdek" bölümü).
 *
 * Kodlama yolunda kayan nokta yok (v0.6'dan beri): bütün model hesapları sabit noktalı tamsayı; log2/2^x/sigmoid
 * tabloları yalnız tamsayı algoritmalarla üretilir (libm kullanılmaz). Bir dosya her derleyici, her optimizasyon düzeyi
 * ve her mimaride (x86-64, ARM64, 32 bit, büyük-endian) bit bit aynı sıkıştırılır ve açılır.
 *
 * Hız (0.19): ana modelin (seviye 4 ve 5) tekrar kümesi döngüleri, 64 bit x86'da AVX2 varsa (gcc ya da clang; -march=native ya da
 * -mavx2), 8'li ve 4'lü şeritlerle koşar. Aynı tamsayı sonuçlarını üretir: dosya, düz C yoluyla (AVX2 yoksa ya da -DVC_SKALER)
 * yazılanla bayt bayt aynıdır. Bellek: paketli dizi kopyası ayrıca tutulmaz (seviye 4 ve 5'te 0.19'dan, 2 ve 3'te 0.20'den beri);
 * bellek dizi boyunun dörtte biri kadar azaldı, dosyalar değişmedi.
 * Hız (0.20): ana modelde olasılık düzeltme tablolarının satırları önceden istenir, bağlam kovalarının istekleri küme
 * güncellemelerinin arasına yayılır, aday doğrulamasında ucuz sınama öne alınır. Yalnız sıra ve ipucu değişikliği: dosyalar aynı.
 * Hız (0.21): kova isteklerini yayma yalnız 2^25 bazdan kısa dizide (uzun dizide yavaşlatıyordu); dosyalar aynı.
 * Seviye 4 (0.20): 2^28 bazdan uzun dizide 64 işaretçi + 16 yuva (bütün insan genomunda -%0,60); kısa dizide dosyalar değişmedi.
 *
 * Derleme : gcc -O2 -march=native -o visionc visionc.c      (clang, -O0..-O3, -ffast-math: aynı dosya)
 * Kullanım: ./visionc c [-M 13.7G | -H 26 -K 26 -T 26] [-S 1] [-a cift:ATCG] [-i 1] [-q] girdi cikti.vc
 *           ./visionc d [-q] cikti.vc geri
 * Dosya biçimi (VSC7) aşağıda "dosya biçimi" bölümünde.
 */
#define _FILE_OFFSET_BITS 64
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#ifdef _WIN32
#include <io.h>
#define isatty _isatty
#ifdef _MSC_VER
#define fseeko _fseeki64
#define ftello _ftelli64
#endif
#else
#include <unistd.h>
#include <sys/mman.h>
#endif

#define SURUM "1.0"

/* Tekrar kümelerinin iç döngüleri AVX2 varsa 8'li (dağılımda 4'lü) şeritlerle koşar; her şerit skaler formülün aynısını aynı
 * genişlikte tamsayılarla hesaplar, sonuç bit bit aynıdır. AVX2 yoksa (ya da -DVC_SKALER ile) skaler yol derlenir. AVX2 yolu yalnız
 * 64 bit x86'da, gcc ya da clang ile derlenir (küçük uçlu bellek düzenine ve o derleyicilerin yerleşiklerine dayanır). */
#if defined(__AVX2__) && defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__)) && !defined(VC_SKALER)
#include <immintrin.h>
#define VC_AVX2 1
#endif

/* -DZAMAN ile derlenirse bölüm bölüm işlemci döngüsü ölçümü (yalnız x86; normal derlemede kod üretmez) */
#ifdef ZAMAN
#include <x86intrin.h>
static uint64_t ZS[10], Z_;
#define ZBAS() (Z_ = __rdtsc())
#define ZBIT(k) (ZS[k] += __rdtsc() - Z_, Z_ = __rdtsc())
#else
#define ZBAS() ((void)0)
#define ZBIT(k) ((void)0)
#endif

/* ==================== tamsayı matematik (her platformda bit bit aynı) ==================== */
/* İşaretli sağa kaydırma C'de "uygulamaya bağlı"; gcc, clang ve MSVC aritmetik kaydırır (taban bölme). Başka türlü
 * davranan bir derleyici dosyayı sessizce farklı üretmesin diye derleme anında denetlenir. */
_Static_assert((-1 >> 1) == -1 && (-7 >> 1) == -4, "right shift of signed integers must be arithmetic");
_Static_assert(((int64_t)-7 >> 1) == -4 && (INT64_C(-1) >> 63) == -1, "right shift of signed integers must be arithmetic");
static inline int64_t asr64(int64_t v, int s) { return v >> s; }   /* taban(v / 2^s) */
static inline int64_t rsh64(int64_t v, int s) { return asr64(v + ((int64_t)1 << (s - 1)), s); } /* en yakına */
static inline int32_t sat32(int64_t v, int32_t lim) { v = v > lim ? lim : v; v = v < -lim ? -lim : v; return (int32_t)v; }
static inline int32_t asr32(int32_t v, int s) { return v >> s; }
static inline int clz64(uint64_t x) {                       /* x > 0 */
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_clzll(x);
#else
    int n = 0; while (!(x >> 63)) { x <<= 1; n++; } return n;
#endif
}
static int32_t LG2T[1026];    /* log2(1 + i/1024), Q24 */
static uint32_t EX2T[1026];   /* 2^(i/1024), Q30 */
static uint64_t isqrt64(uint64_t x) {                      /* taban(karekök(x)) */
    uint64_t r = 0, b = (uint64_t)1 << 62;
    while (b > x) b >>= 2;
    while (b) { if (x >= r + b) { x -= r + b; r = (r >> 1) + b; } else r >>= 1; b >>= 2; }
    return r;
}
static void mat_init(void) {
    for (int i = 0; i < 1024; i++) {                       /* log2: kare al, 2'yi geçerse böl (bit bit) */
        uint64_t v = (uint64_t)(1024 + i) << 20; int64_t r = 0;
        for (int b = 1; b <= 30; b++) {
            v = (v * v) >> 30;
            if (v >= ((uint64_t)1 << 31)) { v >>= 1; r |= (int64_t)1 << (30 - b); }
        }
        LG2T[i] = (int32_t)((r + 32) >> 6);
    }
    LG2T[1024] = LG2T[1025] = 1 << 24;
    uint64_t R[10]; R[0] = isqrt64((uint64_t)2 << 60);     /* 2^(1/2), 2^(1/4), ..., 2^(1/1024), Q30 */
    for (int k = 1; k < 10; k++) R[k] = isqrt64(R[k - 1] << 30);
    for (int i = 0; i < 1024; i++) {
        uint64_t v = (uint64_t)1 << 30;
        for (int b = 9; b >= 0; b--) if (i >> b & 1) v = (v * R[9 - b] + ((uint64_t)1 << 29)) >> 30;
        EX2T[i] = (uint32_t)v;
    }
    EX2T[1024] = EX2T[1025] = (uint32_t)1 << 31;
}
static inline int32_t lg2(uint64_t x) {                    /* log2(x), Q16; x > 0 */
    int k = 63 - clz64(x);
    uint64_t m = k >= 31 ? x >> (k - 31) : x << (31 - k);  /* [2^31, 2^32) */
    uint32_t f = (uint32_t)(m - ((uint64_t)1 << 31));
    uint32_t i = f >> 21, r = (f >> 5) & 0xffff;
    int64_t t = LG2T[i] + (((int64_t)(LG2T[i + 1] - LG2T[i]) * r) >> 16);
    return (int32_t)((((int64_t)k << 24) + t + 128) >> 8);
}
static inline uint32_t ex2(int32_t a) {                    /* 2^(a/65536), a <= 0, Q30 */
    if (a > 0) a = 0;
    if (a <= -(31 << 16)) return 0;
    int32_t ip = (int32_t)asr64(a, 16);                     /* -31..0 */
    uint32_t f = (uint32_t)(a - ip * 65536);
    uint32_t i = f >> 6, r = f & 63;
    uint64_t v = EX2T[i] + (((uint64_t)(EX2T[i + 1] - EX2T[i]) * r) >> 6);
    return (uint32_t)(v >> -ip);
}
static inline uint32_t ex2v(int32_t a) {           /* ex2 ile bit bit aynı; dallanmasız, 32 bit (SIMD'ye uygun) */
    a = a > 0 ? 0 : a;
    uint32_t sifir = a <= -(31 << 16);
    int32_t b = sifir ? 0 : a;
    int32_t ip = b >> 16;
    uint32_t f = (uint32_t)(b - ip * 65536), i = f >> 6, r = f & 63;
    uint32_t v = EX2T[i] + (((EX2T[i + 1] - EX2T[i]) * r) >> 6);
    return sifir ? 0 : v >> (uint32_t)(-ip);
}
static inline uint32_t bol3(uint32_t x) { return (uint32_t)(((uint64_t)x * 0xAAAAAAABu) >> 33); }   /* taban(x/3), her x < 2^32 */
#define LN2Q16 45426            /* ln 2, Q16 */
#define LOG2EQ16 94548          /* log2 e, Q16 */
static int16_t ST16[4096];      /* stretch: ln(p/(1-p)), Q8; p = (2i+1)/8192 */
#define SQL 3071                /* squash girdisi |x| <= 12 (Q8) */
static uint16_t SQT[2 * SQL + 1];
static inline int32_t sq(int32_t x) { if (x > SQL) x = SQL; if (x < -SQL) x = -SQL; return SQT[x + SQL]; }  /* Q16 */
static uint16_t RT[256];        /* sayaç öğrenme hızı 1/(n+1,6), Q16 */
static int16_t CNT12[256];      /* n/(n+2), Q12 */
#define SSN 4096
static uint32_t INV1[SSN + 2];  /* 1/(1 + k/64), Q24 */
static int32_t LG3;             /* log2 3, Q16 */
static void tablo_init(void) {
    static int hazir = 0;
    if (hazir) return;
    hazir = 1;
    mat_init();
    for (int i = 0; i < 4096; i++)
        ST16[i] = (int16_t)rsh64((int64_t)(lg2((uint64_t)(2 * i + 1)) - lg2((uint64_t)(8191 - 2 * i))) * LN2Q16, 24);
    for (int x = 0; x <= SQL; x++) {
        int32_t a = -(int32_t)(((int64_t)x * LOG2EQ16 + 128) >> 8);
        uint64_t e = ex2(a), den = ((uint64_t)1 << 30) + e;
        uint64_t p = (((uint64_t)65536 << 30) + den / 2) / den;
        if (p > 65535) p = 65535;
        SQT[SQL + x] = (uint16_t)p; SQT[SQL - x] = (uint16_t)(x ? 65536 - p : p);
    }
    for (int i = 0; i < 256; i++) RT[i] = (uint16_t)(655360u / (10u * i + 16u));
    for (int c = 0; c < 256; c++) CNT12[c] = (int16_t)((c * 4096 + (c + 2) / 2) / (c + 2));
    for (int k = 0; k <= SSN + 1; k++) INV1[k] = (uint32_t)((((uint64_t)64 << 24) + (64 + k) / 2) / (64 + k));
    LG3 = lg2(3);
}
static inline int32_t inv1(int32_t u) {                    /* u = |z| (Q12) -> 1/(1+|z|), Q24 */
    if (u >= (SSN << 6)) return (int32_t)(((int64_t)1 << 36) / (4096 + u));
    uint32_t k = (uint32_t)u >> 6, f = (uint32_t)u & 63;
    return (int32_t)(INV1[k] - (uint32_t)(((uint64_t)(INV1[k] - INV1[k + 1]) * f) >> 6));
}

/* ==================== model ==================== */
#define NM 12
static const int ORD[NM] = {1, 2, 3, 4, 6, 8, 11, 12, 14, 16, 20, 24};
static int HBH = 22;     /* karma bağlam tabloları 2^HBH kova; 2k <= HBH olan dereceler doğrudan */
static int K2B = 22;     /* k=20 halka dizini: 2^K2B kova x 4 yuva */
static int MTB = 22;     /* eşleşme modeli tablosu: 2^MTB konum */
static int K2S = 1;      /* k=20 dizinine her K2S konumda bir yaz (1 = hepsi) */
#define ML 20            /* eşleşme modeli için en kısa birebir eşleşme */
static int RK = 12, S11 = 16, R1B = 22;   /* tekrar tohumu k, yuva sayısı, karma dizin biti (2k <= R1B ise doğrudan) */
/* Aralıklı tohum (biçim 7): kısa tohum dizininin anahtarı, son SPW bazlık pencereden maskeyle seçilen RK bazdır. SPM'nin d. biti 1 ise
 * şimdiki baza uzaklığı d olan baz anahtara girer (bit 0 ve bit SPW-1 hep 1; 1 sayısı = RK). SPW = 0: son RK bitişik baz (biçim 6'daki gibi).
 * Anahtar genişliği ve dizin boyu aynıdır; aralıklı tohumda isabetler ardışık konumlarda bağımsızlaşır, bozulmuş kopyalar daha erken bulunur. */
static int SPW = 0; static uint32_t SPM = 0;
static int SPN = 0; static uint64_t SPMR = 0;       /* türetilen: parça sayısı; maske paketli dizi düzeninde (en eski baz düşük bitlerde, 2 bit/baz) */
static uint8_t SPS[16], SPL[16], SPO[16];           /* parçalar (h düzeni: en yeni baz düşük bitlerde): kaynak kaydırma, bit uzunluğu, hedef kaydırma */
static inline uint64_t sp_topla(uint64_t x) {
    uint64_t r = 0;
    for (int k = 0; k < SPN; k++) r |= ((x >> SPS[k]) & (((uint64_t)1 << SPL[k]) - 1)) << SPO[k];
    return r;
}
static int sp_gecerli(void) {
    if (!SPW) return SPM == 0;
    if (SPW < 8 || SPW > 32 || !(SPM & 1) || !(SPM >> (SPW - 1) & 1) || (SPW < 32 && SPM >> SPW)) return 0;
    int c = 0; for (int d = 0; d < SPW; d++) c += (int)(SPM >> d & 1);
    return c == RK;
}
static void sp_kur(void) {                          /* SPW, SPM geçerli olmalı (sp_gecerli) */
    int ag = 0;
    SPN = 0; SPMR = 0;
    for (int d = 0; d < SPW; ) {
        if (!(SPM >> d & 1)) { d++; continue; }
        const int b = d; while (d < SPW && (SPM >> d & 1)) d++;
        SPS[SPN] = (uint8_t)(2 * b); SPL[SPN] = (uint8_t)(2 * (d - b)); SPO[SPN] = (uint8_t)(2 * ag); SPN++; ag += d - b;
    }
    for (int d = 0; d < SPW; d++) if (SPM >> d & 1) SPMR |= (uint64_t)3 << (2 * (SPW - 1 - d));
}
#define S20 4
#define NYE 5            /* yerel bileşim modelleri (v0.9) */
#define NIN0 (NM + 5)    /* modeller + ileri eşleşme + ters eşleşme + sabit + ileri küme + ters küme */
#define NXC 2            /* düzeltme tablosu girdileri (v0.13; özellik kapalıyken 0) */
#define NKD 3            /* kodon modeli girdileri (v0.14; özellik kapalıyken 0) */
#define NIN1 (NIN0 + NYE + NXC) /* + yerel bileşim ve düzeltme tablosu girdileri (özellikler kapalıyken 0: v0.8 ile aynı sonuç) */
#define NIN 32           /* NIN1 + NKD = 27 girdi; 32'ye tamamlanır (fazlası hep 0, sonuç aynı): karıştırıcı döngüleri tam vektör katı */
_Static_assert(NIN1 + NKD <= NIN, "number of mixer inputs");
#define RCAP 256
/* tekrar işaretçisi: l = log2(ağırlık) Q16; y = kaçırma ortalaması Q16; isabet oranı önbelleği */
/* tekrar kümesi, alan dizileri (SoA) biçiminde: derleyici işaretçiler üzerinde SIMD yapabilsin.
 * l = log2(ağırlık) Q16; y = kaçırma ortalaması Q16; lqh/lqm/q = isabet oranı önbelleği;
 * v = ex2(l - mc): son normalizasyonda hesaplanan doğrusal ağırlık (en büyük l değişmediyse dağılımda yeniden kullanılır) */
typedef struct {
    int n; int32_t mc;
    int64_t pos[RCAP];
    int32_t l[RCAP], y[RCAP], lqh[RCAP], lqm[RCAP];
    uint32_t q[RCAP], v[RCAP];
    uint32_t nh[RCAP], nt[RCAP];                  /* değerler 16 bite sığar (65535'te yarılanır); alan 32 bit: şeritler eş genişlikte */
    uint32_t a3[RCAP], b3[RCAP];                  /* w = 65536 - q: a3 = w / 3, b3 = w % 3 (bölmesiz (1-q)/3 için) */
    uint32_t vok[RCAP], kac[RCAP], s[RCAP];      /* s: işaretçinin bu adımda tahmin ettiği baz */
} Kume;
static int PA4 = 6, PB4 = 2;                  /* q = (4nh + PA4) / (4nt + PA4 + PB4): 1,5 ve 0,5 */
static int REPL = 1, RMAX = 64;
static int32_t RG = 58982, RBETA = 58982, RLIM = 9 << 16, IND_T = 1 << 16, LWINIT = -435412;   /* Q16 */
#define LMIN (-6531176)                         /* log2(1e-30), Q16 */
static int32_t LQH0, LQM0; static uint32_t Q0, A30, B30;
static uint32_t *R11, *R20, *MT;
static Kume KF, KR;
static uint64_t *W2;                              /* paketli dizi, 2 bit/baz (bitboard karşılaştırmaları için) */
/* Dizinin kendisi de bellekte 2 bit/baz tutulur (0.15.2; önce 1 bayt/baz): baz i, kelime i/32'nin 2(i mod 32). bitlerinde.
 * DZ_KOY sıfırlı belleğe bir kez (ya da aynı değerle) yazar. Tablo planı (plan_bayt) diziyi hâlâ 1 bayt/baz sayar: seçilen
 * tablo boyları ve çıktı değişmez, gerçek bellek baz başına ~0,75 bayt daha azdır. */
#define DZ(d, i) ((int)((d)[(uint64_t)(i) >> 5] >> (((uint64_t)(i) & 31) * 2)) & 3)
#define DZ_KOY(d, i, v) ((d)[(uint64_t)(i) >> 5] |= (uint64_t)(v) << (((uint64_t)(i) & 31) * 2))
#define DZ_BAYT(n) ((((uint64_t)(n) >> 5) + 2) * 8)
static inline uint64_t pakk(int64_t s, int k) {   /* s..s+k-1 bazları (k <= 32), s en düşük bitlerde */
    uint64_t w = (uint64_t)s >> 5; unsigned sh = (unsigned)(s & 31) * 2;
    uint64_t v = (W2[w] >> sh) | ((W2[w + 1] << 1) << (63 - sh));
    return k >= 32 ? v : v & (((uint64_t)1 << (2 * k)) - 1);
}
static inline uint32_t pak8(int64_t s) {          /* s..s+7 bazları, 16 bit, s en düşük bitlerde */
    uint64_t w = (uint64_t)s >> 5; unsigned sh = (unsigned)(s & 31) * 2;
    return (uint32_t)(((W2[w] >> sh) | ((W2[w + 1] << 1) << (63 - sh))) & 0xFFFF);
}
#define NF (KF.n)
#define NR (KR.n)
static int LM[3][2];
static int USE_SSE = 1, USE_INDEL = 1, K2 = 20;
#define AB 33
static int32_t APM1[3 * 256 * 16][AB], APM2[3 * 64 * 16][AB];  /* Q24; x16: rejim sınıfları (OZ_AP1; OZ_APH, OZ_AP2G) */
#define AP3K 7                                                    /* 3. SSE'nin bağlam derecesi (v0.9, OZ_AP3) */
static int32_t APM3[3 << (2 * AP3K)][AB];

typedef struct { uint16_t chk; uint16_t p[3]; uint8_t n[3]; uint8_t pad[5]; } Bucket;
static Bucket *T[NM];
static int direct[NM];
#define NMX 3
#define WS1 (3 * 8 * 4)
#define WS2 (3 * 16)
#define WLIM (1 << 30)                             /* öğrenilen ağırlıklar Q24, |w| <= 64 */
static int32_t W[54 * 4][NIN], W1[WS1 * 4][NIN], W2m[WS2 * 4][NIN], WF[3 * 4][NMX + 1];   /* x4: rejim sınıfı (v0.9) */
static int MX = 3, NLIM = 255;
/* ---- v0.9 modeli: karıştırıcılara "rejim" bilgisi. YER = 1 ve OZ = 0 iken model v0.8 ile birebir aynıdır. ----
 * Yakın geçmişteki hata: kodlanan her bitte |y - p| (Q16) üstel ortalaması, iki pencere (2^-HAR uzun, 2^-HAR2 kısa).
 * Yerel GC: son bazların G/C oranının üstel ortalaması (2^-GCR). İkisi de eşiklerle 4 sınıfa ayrılır ve ağırlık
 * kümesi seçimine eklenir. Yerel bileşim: sabit hızla (2^-YR) uyarlanan 0. (iki hız), 1., 2., 3. derece olasılıkları. */
static int YER = 2;          /* karma tablolarda küme yolu: 1 = tek kova, hep üzerine yaz; 2 = komşu iki kovadan kök sayacı küçük olan atılır */
static int OZ = 511;         /* özellik bitleri: */
#define OZ_YEREL 1           /*   yerel bileşim modelleri (NYE ek girdi) */
#define OZ_HATA 2            /*   2. karıştırıcının kümesi: + uzun pencereli hata sınıfı */
#define OZ_HAT2 4            /*   1. karıştırıcının kümesi: + kısa pencereli hata sınıfı */
#define OZ_GCK 8             /*   3. karıştırıcının kümesi: + yerel GC sınıfı */
#define OZ_WFH 16            /*   son katman karıştırıcısının kümesi: + uzun pencereli hata sınıfı */
#define OZ_APH 32            /*   2. SSE bağlamı: + uzun pencereli hata sınıfı */
#define OZ_AP1 64            /*   1. SSE bağlamı: + kısa pencereli hata sınıfı ve yerel GC sınıfı */
#define OZ_AP2G 128          /*   2. SSE bağlamı: + yerel GC sınıfı */
#define OZ_AP3 256           /*   3. SSE: son AP3K bazın bağlamıyla; son olasılık (pm + 2a1 + 2a2 + 2a3) / 7 */
#define OZ_HEPSI 511         /*   rejim özelliklerinin hepsi */
#define OZ_XCM 512           /*   düzeltme tablosu: tekrar kümesinin en olası bazı x düzeyi x son 2 baz */
#define OZ_KOD 1024          /*   kodon modeli: okuma çerçevesi takibi, sınıf x bağlam tabloları */
#define OZ_TUM 2047          /*   hepsi (ana modelin varsayılanı) */
static int YR[NYE] = {4, 6, 4, 4, 5};
/* Düzeltme tablosu (OZ_XCM, v0.13). Bağlam = kümenin en olası bazı (küme yoksa 4) x düzey (o bazın log2 olasılık oranı,
 * 8 kademe) x son 2 baz; düğüm başına 16 bit olasılık (başlangıç 32768, uyarlama 2^-5). İki tablo: 1. girdi ileri ve ters
 * kümeden oranı yüksek olanın, 2. girdi ötekinin bağlamıyla. Karıştırıcılara 2 ek girdi (ST16). */
static uint16_t XM[2][5 * 8 * 16][3];
static inline void x_tepe(const uint64_t *D, int *ts, int32_t *lo) {   /* en olası baz ve log2(olasılık oranı), Q16 */
    int s = 0; uint64_t top = D[0], tum = D[0];
    for (int k = 1; k < 4; k++) { tum += D[k]; if (D[k] > top) { top = D[k]; s = k; } }
    const uint64_t kalan = tum - top;
    *ts = s; *lo = !top ? -(40 << 16) : !kalan ? (40 << 16) : lg2(top) - lg2(kalan);
}
static inline int x_duzey(int32_t lo) {          /* oran < 1/2: 0; [1/2,1): 1; [1,2): 2; ... ; >= 32: 7 */
    int v = (int)asr32(lo, 16) + 2;
    return v < 0 ? 0 : v > 7 ? 7 : v;
}
/* Kodon modeli (OZ_KOD, v0.14). Protein kodlayan dizide bazın istatistiği kodon içindeki konumuna (0, 1, 2) ve genin hangi
 * zincirde olduğuna bağlıdır. Yedi sınıf: ileri zincir kodon konumu 0-1-2, ters zincir 0-1-2, kodlamayan. Yedi hipotez
 * (3 çerçeve kayması x 2 zincir + kodlamayan) yarışır: her hipotez için, o hipotezin sınıf atamasıyla son bazların maliyetinin
 * (bit; KDP dereceli tablo) üstel ortalaması tutulur; en ucuz hipotezin sınıfı bazın sınıfıdır. Tablolar sınıf x son k baz
 * (KDO dereceleri), düğüm başına 16 bit olasılık, uyarlama 2^-KDH; karıştırıcılara NKD ek girdi. Her güncelleme karşı zincirin
 * sınıfına ters-tamamlayıcı olarak da yazılır (kodon konumu 0 <-> 2): ters zincirdeki genler ileri zincirdekilerden öğrenilenle
 * tahmin edilir. Bütün ayarlar sabit. Ölçüm (E. coli, -7): 1.080.385 -> 1.050.8xx bayt; altı dereceyle (1,2,3,5,6,7) yalnız
 * %0,08 daha küçük, süre bedeli iki katı: üç derece seçildi. İnsan DNA'sında etkisiz (girdilerin ilk ağırlığı 0). */
#define KDS 7
#define KDP 1                                    /* puanlama: KDO[KDP] = 3. derece tablo */
#define KDH 6
#define KDU 6                                    /* hipotez puanı ortalaması 2^-KDU */
static const int KDO[NKD] = {2, 3, 5};
static uint16_t KDT[NKD][KDS << 10][3];
static int32_t KDPU[KDS];                        /* hipotez puanları: bit/baz, Q16 */
static int32_t KDL[4097];                        /* maliyet tablosu: -log2((16j + 8) / 65536), Q16 */
static inline int kd_sinif(int hip, int i3) { return hip == 6 ? 6 : (hip / 3) * 3 + (i3 + hip % 3) % 3; }
static inline void kd_gun(uint16_t *q, int y) {
    int v = *q; v += asr32((y ? 65535 : 0) - v, KDH); if (v < 32) v = 32; if (v > 65503) v = 65503; *q = (uint16_t)v;
}
static int HAR = 6, HAR2 = 3, GCR = 5;
static int HAE[3] = {9830, 19660, 26214}, HAE2[3] = {9830, 19660, 26214}, GCE[3] = {21627, 27525, 34079};   /* sınıf eşikleri, Q16: 0,15 0,30 0,40 | 0,33 0,42 0,52 */
static uint16_t YL0a[3], YL0b[3], YL1[4][3], YL2[16][3], YL3[64][3];
static int32_t LR = 67109, LR2 = 33554;          /* 0,004 ve 0,002, Q24 */
/* gizli katmanlı düzeltici ağ (karıştırıcının logitine artık ekler) */
#define NNI 40
#define NHM 128
static int NN = 1, NH = 32;
static int32_t NLR = 201327;                     /* 0,012, Q24 */
static int32_t WH[NHM][NNI], VH[NHM + 1];
static uint32_t rng_s = 12345u;
static uint16_t MPF[16][3], MPR[16][3];
static int child[3][2], plen[4], pnode[4][3], pbit[4][3];
static const char *BS = "ACGT";
static int SESSIZ = 0;
static uint64_t AYRILAN = 0;

static int code(char c) { const char *q = c ? strchr(BS, c) : NULL; return q ? (int)(q - BS) : -1; }

static double simdi(void) {
#if defined(CLOCK_MONOTONIC) && !defined(_WIN32)
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + t.tv_nsec * 1e-9;
#else
    return (double)clock() / CLOCKS_PER_SEC;
#endif
}

static long tepe_kb(void) {                      /* Linux: süreç tepe bellek (VmHWM, kB) */
    FILE *f = fopen("/proc/self/status", "r"); char s[256]; long v = -1;
    if (!f) return -1;
    while (fgets(s, sizeof s, f)) if (!strncmp(s, "VmHWM:", 6)) { v = atol(s + 6); break; }
    fclose(f); return v;
}

static void *buyuk(uint64_t sz) {                /* büyük tablolar: 2 MB hizalı, büyük sayfa önerisi, sıfırlı */
    void *p = NULL;
    if (sz > (uint64_t)SIZE_MAX / 2) { fprintf(stderr, "out of memory (%.2f GB requested)\n", sz / 1e9); exit(1); }
#ifndef _WIN32
    if (sz >= ((uint64_t)1 << 21)) {
        if (posix_memalign(&p, (size_t)1 << 21, (size_t)sz)) p = NULL;
#ifdef MADV_HUGEPAGE
        if (p) madvise(p, (size_t)sz, MADV_HUGEPAGE);
#endif
        if (p) memset(p, 0, (size_t)sz);
    } else
#endif
    p = calloc(1, sz ? (size_t)sz : 1);
    if (!p) { fprintf(stderr, "out of memory (%.2f GB requested)\n", sz / 1e9); exit(1); }
    AYRILAN += sz;
    return p;
}

static int findp(int node, int sym, int d) {
    if (d >= 3) return 0;                          /* ağaç en çok 3 düzey */
    for (int y = 0; y < 2; y++) {
        int c = child[node][y];
        pnode[sym][d] = node; pbit[sym][d] = y;
        if (c == -(sym + 1)) { plen[sym] = d + 1; return 1; }
        if (c >= 0 && findp(c, sym, d + 1)) return 1;
    }
    return 0;
}

static int leafmask(int c) { return c < 0 ? 1 << (-c - 1) : leafmask(child[c][0]) | leafmask(child[c][1]); }

static int build_tree(const char *spec) {           /* 0: hatalı */
    int s[4];
    const char *q = strchr(spec, ':');
    if (!q || strlen(q + 1) != 4) return 0;
    for (int i = 0; i < 4; i++) { s[i] = code(q[1 + i]); if (s[i] < 0) return 0; }
    for (int i = 0; i < 4; i++) for (int j = 0; j < i; j++) if (s[i] == s[j]) return 0;
    if (!strncmp(spec, "zincir:", 7)) {           /* X? -> Y? -> Z/W */
        child[0][1] = -(s[0] + 1); child[0][0] = 1;
        child[1][1] = -(s[1] + 1); child[1][0] = 2;
        child[2][1] = -(s[2] + 1); child[2][0] = -(s[3] + 1);
    } else if (!strncmp(spec, "cift:", 5)) {      /* {X,Y} | {Z,W} */
        child[0][1] = 1; child[0][0] = 2;
        child[1][1] = -(s[0] + 1); child[1][0] = -(s[1] + 1);
        child[2][1] = -(s[2] + 1); child[2][0] = -(s[3] + 1);
    } else return 0;
    for (int sym = 0; sym < 4; sym++) if (!findp(0, sym, 0)) return 0;
    for (int nd = 0; nd < 3; nd++) for (int y = 0; y < 2; y++) LM[nd][y] = leafmask(child[nd][y]);
    return 1;
}

/* ---- bellek planı ---- */
static uint64_t tablo_bayt(int hbh) {
    uint64_t s = 0;
    for (int m = 0; m < NM; m++) { int k = ORD[m]; s += ((2 * k <= hbh) ? (1ULL << (2 * k)) : (1ULL << hbh)) * sizeof(Bucket); }
    return s;
}
#define EK_BAYT (32ULL << 20)   /* karıştırıcı, SSE, G/Ç tamponları, kod, yığın */
static uint64_t dizi_bayt(uint64_t n) { return n + ((n >> 5) + 2) * 8; }   /* dizi (1 bayt/baz) + paketli kopya W2 (2 bit/baz) */
static uint64_t plan_bayt(uint64_t n, int rm, int hbh, int k2b, int mtb, int r1b) {
    uint64_t s = dizi_bayt(n) + tablo_bayt(hbh) + (4ULL << mtb) + EK_BAYT;
    if (rm) s += ((uint64_t)S11 * 4 << (2 * RK <= r1b ? 2 * RK : r1b)) + (K2 ? ((uint64_t)S20 * 4 << k2b) : 0);
    return s;
}
static void butce(uint64_t n, int rm, uint64_t B) {   /* bütçeye sığan en büyük boyutlar: sırayla birer artır */
    /* Tohum dizini (k=12, 2^22 kova x S11 yuva) bütçeyle büyütülmez: chr21'de 22 -> 24 bit 1.144 bayt kötü (v0.10.1'de ölçüldü).
     * Bütün genomda da büyük dizin (k=13, 2^26 kova; tablolar küçülür) kazandırmadı: ilk ~1,4 G bazda kazanç, sonra kayıp;
     * T2T'de toplam -%0,04 ve %26 daha yavaş (0.14'te ölçüldü). Elle seçilebilir: DNACM_RK, DNACM_R1B (başlığa yazılır). */
    int v[3] = {22, 22, 22}, cap[3], lg = 0;
    while (lg < 40 && (1ULL << lg) < n) lg++;
    cap[0] = lg + 1; cap[1] = lg - 1; cap[2] = lg + 1;
    for (int j = 0; j < 3; j++) { if (cap[j] > 32) cap[j] = 32; if (cap[j] < 22) cap[j] = 22; }
    if (plan_bayt(n, rm, 22, 22, 22, R1B) > B) {
        fprintf(stderr, "budget too small: at least %.2f GB needed\n", plan_bayt(n, rm, 22, 22, 22, R1B) / 1e9); exit(1);
    }
    for (int ilerle = 1; ilerle;) {
        ilerle = 0;
        for (int j = 0; j < 3; j++) {
            if (v[j] >= cap[j]) continue;
            v[j]++;
            if (plan_bayt(n, rm, v[0], v[1], v[2], R1B) <= B) ilerle = 1; else v[j]--;
        }
    }
    HBH = v[0]; K2B = v[1]; MTB = v[2];
}

#define LQT 1024
static int32_t LGA[LQT], LGD[LQT], LGM[LQT];     /* lg2(4k+PA4), lg2(4k+PA4+PB4), lg2(4k+PB4)-lg2(3): sayaç tabloları */
static void lq_init(void) {
    for (unsigned k = 0; k < LQT; k++) {
        LGA[k] = lg2(4u * k + (unsigned)PA4); LGD[k] = lg2(4u * k + (unsigned)(PA4 + PB4)); LGM[k] = lg2(4u * k + (unsigned)PB4) - LG3;
    }
}
static inline void kq(Kume *K, int r) {             /* isabet oranı q ve log2 q, log2((1-q)/3); seyrek yol (nt >= LQT) */
    unsigned nt = K->nt[r], nh = K->nh[r], nm = nt - nh;
    int32_t ld = nt < LQT ? LGD[nt] : lg2(4u * nt + (unsigned)(PA4 + PB4));
    K->lqh[r] = (nh < LQT ? LGA[nh] : lg2(4u * nh + (unsigned)PA4)) - ld;
    K->lqm[r] = (nm < LQT ? LGM[nm] : lg2(4u * nm + (unsigned)PB4) - LG3) - ld;
    K->q[r] = ex2(K->lqh[r]) >> 14;
    uint32_t w = 65536 - K->q[r]; K->a3[r] = bol3(w); K->b3[r] = w - 3 * K->a3[r];
}

static void init(int rm) {
    tablo_init(); sp_kur();
    for (int m = 0; m < NM; m++) {
        int k = ORD[m];
        direct[m] = (2 * k <= HBH);
        uint64_t sz = direct[m] ? ((uint64_t)1 << (2 * k)) : ((uint64_t)1 << HBH);
        T[m] = (Bucket *)buyuk(sz * sizeof(Bucket));
        for (uint64_t i = 0; i < sz; i++) T[m][i].p[0] = T[m][i].p[1] = T[m][i].p[2] = 32768;
    }
    for (int w = 0; w < 54 * 4; w++) for (int i = 0; i < NIN; i++) W[w][i] = 2516582;      /* 0,15 */
    for (int w = 0; w < WS1 * 4; w++) for (int i = 0; i < NIN; i++) W1[w][i] = 2516582;
    for (int w = 0; w < WS2 * 4; w++) for (int i = 0; i < NIN; i++) W2m[w][i] = 2516582;
    for (int i = NIN1; i < NIN; i++) {            /* kodon girdileri 0 ağırlıkla başlar: kodlamayan dizide gürültü katmasın */
        for (int w = 0; w < 54 * 4; w++) W[w][i] = 0;
        for (int w = 0; w < WS1 * 4; w++) W1[w][i] = 0;
        for (int w = 0; w < WS2 * 4; w++) W2m[w][i] = 0;
    }
    if (OZ & OZ_KOD) {
        for (int k = 0; k < NKD; k++) for (int c = 0; c < (KDS << (2 * KDO[k])); c++) KDT[k][c][0] = KDT[k][c][1] = KDT[k][c][2] = 32768;
        for (int q = 0; q < KDS; q++) KDPU[q] = 2 << 16;
        for (int j = 0; j < 4096; j++) KDL[j] = (16 << 16) - lg2((uint64_t)(16 * j + 8));
    }
    rng_s = 12345u;
    for (int j = 0; j < NHM; j++) {                 /* (U[0,1) - 0,5) * 0,3, Q24 */
        for (int i = 0; i < NNI; i++) {
            rng_s = rng_s * 1664525u + 1013904223u;
            WH[j][i] = (int32_t)(((int64_t)(rng_s >> 8) - 8388608) * 3 / 10);
        }
        VH[j] = 0;
    }
    VH[NHM] = 0;
    for (int w = 0; w < 3 * 4; w++) { for (int i = 0; i <= NMX; i++) WF[w][i] = i == 0 ? (1 << 24) : 0; }
    for (int j = 0; j < AB; j++) {
        int32_t v = sq((j - 16) * 128) << 8;
        for (int c = 0; c < 3 * 256 * 16; c++) APM1[c][j] = v;
        for (int c = 0; c < 3 * 64 * 16; c++) APM2[c][j] = v;
        if (OZ & OZ_AP3) for (int c = 0; c < (3 << (2 * AP3K)); c++) APM3[c][j] = v;
    }
    for (int nd = 0; nd < 3; nd++) {
        YL0a[nd] = YL0b[nd] = 32768;
        for (int c = 0; c < 4; c++) YL1[c][nd] = 32768;
        for (int c = 0; c < 16; c++) YL2[c][nd] = 32768;
        for (int c = 0; c < 64; c++) YL3[c][nd] = 32768;
    }
    for (int i = 0; i < 16; i++) for (int j = 0; j < 3; j++) MPF[i][j] = MPR[i][j] = 49152;
    lq_init();
    { static Kume k0; memset(&k0, 0, sizeof k0); kq(&k0, 0); LQH0 = k0.lqh[0]; LQM0 = k0.lqm[0]; Q0 = k0.q[0]; A30 = k0.a3[0]; B30 = k0.b3[0]; }
    MT = (uint32_t *)buyuk((uint64_t)4 << MTB);
    if (rm) {
        R11 = (uint32_t *)buyuk((uint64_t)S11 * 4 << (2 * RK <= R1B ? 2 * RK : R1B));
        if (K2) R20 = (uint32_t *)buyuk((uint64_t)S20 * 4 << K2B);
    }
}

static void tablo_birak(void) {                    /* bütün büyük tabloları bırak (sızıntı denetimi temiz kalsın) */
    for (int m = 0; m < NM; m++) { free(T[m]); T[m] = NULL; }
    free(MT); free(R11); free(R20); MT = R11 = R20 = NULL;
}
static void temizle(uint64_t *seq) { tablo_birak(); free(seq); }

static inline uint64_t hsh(uint64_t c, int k) {
    uint64_t h = (c + 1) * 0x9E3779B97F4A7C15ULL ^ ((uint64_t)k * 0xD6E8FEB86659FD93ULL);
    h ^= h >> 29; h *= 0xBF58476D1CE4E5B9ULL; h ^= h >> 32;
    return h;
}


/* kova: karma bir kez hesaplanır (önceden getirme için erken), kova sonra alınır; bucket() ile aynı sonuç */
#if defined(__GNUC__) || defined(__clang__)
#define ONAL(p) __builtin_prefetch((const void *)(p), 1, 3)
#define ONALO(p) __builtin_prefetch((const void *)(p), 0, 3)      /* yalnız okunacak */
#else
#define ONAL(p) ((void)0)
#define ONALO(p) ((void)0)
#endif
static inline void onal_apm(const void *satir) {  /* SSE tablosunun bir satırı (AB x 4 = 132 bayt): dokunduğu üç önbellek satırı */
    const char *p = (const char *)satir; ONAL(p); ONAL(p + 64); ONAL(p + 128); (void)p;
}
static inline uint64_t kova_karma(int m, uint64_t ctx) { return direct[m] ? ctx : hsh(ctx, ORD[m]); }
static inline Bucket *kova_adres(int m, uint64_t kh) { return direct[m] ? &T[m][kh] : &T[m][kh >> (64 - HBH)]; }
static inline Bucket *kova_al(int m, uint64_t kh) {
    if (direct[m]) return &T[m][kh];
    Bucket *b = &T[m][kh >> (64 - HBH)];
    uint16_t chk = (uint16_t)((kh >> 8) | 1);
    if (YER == 2) {                                 /* iki kovalık küme (aynı önbellek satırı): eşleşen yoksa az görülmüş olan atılır */
        Bucket *g = &T[m][(kh >> (64 - HBH)) & ~(uint64_t)1];
        const int e1 = g[1].chk == chk;             /* chk hep tek sayı, boş kova 0: ikisi birden eşleşemez */
        if ((g[0].chk == chk) | e1) return g + e1;
        b = g + (g[1].n[0] < g[0].n[0]);
    } else if (b->chk == chk) return b;
    b->chk = chk; b->p[0] = b->p[1] = b->p[2] = 32768; b->n[0] = b->n[1] = b->n[2] = 0;
    return b;
}
static inline void upd(Bucket *b, int node, int y) {
    int n = b->n[node];
    int p = b->p[node];
    int target = y ? 65535 : 0;
    p += (int)asr64((int64_t)(target - p) * RT[n], 16);
    if (p < 32) p = 32;
    if (p > 65503) p = 65503;
    b->p[node] = (uint16_t)p;
    if (n < NLIM) b->n[node] = (uint8_t)(n + 1);
}
static inline void updm(uint16_t *p, int ok) { int v = *p; v += ok ? (65535 - v) >> 5 : -(v >> 5); *p = (uint16_t)v; }

static inline int32_t dot_q8(const int32_t *w, const int32_t *x, int n) {   /* Q24 x Q8 -> Q8 */
    int64_t s = 0;
    for (int j = 0; j < n; j++) s += (int64_t)w[j] * x[j];
    return (int32_t)rsh64(s, 24);
}
/* w <- w + taban((err x lr + 2^23) / 2^24), ±WLIM'e kırpılır. Öğrenme hızı 2^18'i geçmiyorsa (varsayılanlar 67109 ve 33554) aynı
 * sonuç 32 bitlik işlemlerle bulunur: t = err lr = th 2^16 + tl (0 <= tl < 2^16) ise taban((t x + 2^23) / 2^24) =
 * taban((th x + taban((tl x + 2^23) / 2^16)) / 2^8). |err| <= 2^16, |x| <= 5120 (girdiler ST16 ve kırpılmış toplamlar) iken
 * |th x| < 2^31. Döngü 32 bitlik olduğundan derleyici 8'li şeritlerle koşturur. */
static inline void train(int32_t *w, const int32_t *x, int n, int32_t err, int32_t lr) {   /* err Q16 */
    if (lr <= (1 << 18)) {
        const int64_t t = (int64_t)err * lr;
        const int32_t th = (int32_t)asr64(t, 16), tl = (int32_t)(t - (int64_t)th * 65536);
        for (int j = 0; j < n; j++) {
            const int32_t v = w[j] + asr32(th * x[j] + asr32(tl * x[j] + (1 << 23), 16), 8);
            w[j] = v > WLIM ? WLIM : v < -WLIM ? -WLIM : v;
        }
        return;
    }
    for (int j = 0; j < n; j++) w[j] = sat32(w[j] + rsh64((int64_t)err * x[j] * lr, 24), WLIM);
}

/* karıştırıcı girdileri: yerel bileşim kapalıyken son NYE girdi hep 0; o zaman kısa döngü (aynı sonuç, v0.8 hızı) */
static inline int32_t dot_g(const int32_t *w, const int32_t *x, int tam) {
    return tam == 2 ? dot_q8(w, x, NIN) : tam ? dot_q8(w, x, NIN1) : dot_q8(w, x, NIN0);
}
static inline void train_g(int32_t *w, const int32_t *x, int tam, int32_t err, int32_t lr) {
    if (tam == 2) train(w, x, NIN, err, lr); else if (tam) train(w, x, NIN1, err, lr); else train(w, x, NIN0, err, lr);
}

/* ---- bayt tamponu ve değişken uzunluklu tamsayı (LEB128) ---- */
typedef struct { uint8_t *b; size_t n, cap; } Tampon;
static void tb_bayt(Tampon *t, int c) {
    if (t->n == t->cap) {
        size_t yc = t->cap ? t->cap * 2 : 4096;
        uint8_t *y = (uint8_t *)realloc(t->b, yc);
        if (!y) { fprintf(stderr, "out of memory\n"); exit(1); }
        t->b = y; t->cap = yc;
    }
    t->b[t->n++] = (uint8_t)c;
}
static void tb_vu(Tampon *t, uint64_t v) { while (v >= 128) { tb_bayt(t, (int)(v & 127) | 128); v >>= 7; } tb_bayt(t, (int)v); }
static void tb_ekle(Tampon *t, const uint8_t *p, size_t k) { for (size_t i = 0; i < k; i++) tb_bayt(t, p[i]); }
static void tb_bosalt(Tampon *t) { free(t->b); t->b = NULL; t->n = t->cap = 0; }
typedef struct { const uint8_t *b; size_t n, i; int hata; } Okur;   /* sınır denetimli okuyucu */
static uint64_t ok_vu(Okur *o) {
    uint64_t v = 0;
    for (int s = 0; ; s += 7) {
        if (o->i >= o->n || s > 63) { o->hata = 1; return 0; }
        int c = o->b[o->i++];
        if (s == 63 && (c & 126)) { o->hata = 1; return 0; }
        v |= (uint64_t)(c & 127) << s;
        if (!(c & 128)) return v;
    }
}
static int ok_bayt(Okur *o) { if (o->i >= o->n) { o->hata = 1; return 0; } return o->b[o->i++]; }

/* ---- aritmetik kodlayıcı (32 bit, taşmasız); çıkış bir tampona ya da dosyaya, giriş bir tampondan ya da dosyadan ---- */
static uint32_t x1, x2, xx;
static FILE *fo, *fi;
static Tampon *OB;                               /* NULL ise fo'ya yazılır */
static const uint8_t *IB; static size_t IL, IP; /* NULL ise fi'den okunur; sondan sonrası 0 */
static inline void cik_bayt(int c) { if (OB) tb_bayt(OB, c); else putc(c, fo); }
static inline int gir_bayt(void) {
    if (IB) return IP < IL ? IB[IP++] : 0;
    int c = getc(fi); return c == EOF ? 0 : c;
}
static void enc(int y, int p16) {
    uint32_t xm = x1 + (uint32_t)(((uint64_t)(x2 - x1) * (uint32_t)p16) >> 16);
    if (y) x2 = xm; else x1 = xm + 1;
    while (((x1 ^ x2) & 0xff000000u) == 0) { cik_bayt((int)(x2 >> 24)); x1 <<= 8; x2 = (x2 << 8) | 255; }
}
static int dec(int p16) {
    uint32_t xm = x1 + (uint32_t)(((uint64_t)(x2 - x1) * (uint32_t)p16) >> 16);
    int y = xx <= xm;
    if (y) x2 = xm; else x1 = xm + 1;
    while (((x1 ^ x2) & 0xff000000u) == 0) { x1 <<= 8; x2 = (x2 << 8) | 255; xx = (xx << 8) | (uint32_t)gir_bayt(); }
    return y;
}
static void kod_bas(void) { x1 = 0; x2 = 0xffffffffu; }
/* bitiş: [x1, x2] içinde, ardı sıfırlarla dolan en kısa değeri yaz (en çok 1 bayt; açıcı eksik baytları 0 okur) */
static void kod_bitir(void) {
    for (int k = 0; k <= 4; k++) {
        uint64_t birim = (uint64_t)1 << (32 - 8 * k), v = ((uint64_t)x1 + birim - 1) / birim * birim;
        if (v <= x2) { for (int j = 0; j < k; j++) cik_bayt((int)(v >> (24 - 8 * j)) & 255); return; }
    }
}
static void ac_bas(void) { x1 = 0; x2 = 0xffffffffu; xx = 0; for (int i = 0; i < 4; i++) xx = (xx << 8) | (uint32_t)gir_bayt(); }

static inline int pop32(uint32_t v);
static inline uint32_t esit32(uint64_t a, uint64_t b);
static inline uint64_t cevir_grup(uint64_t v);
#ifdef VC_AVX2
static const int32_t SERIT[16] = {-1, -1, -1, -1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0};
static inline __m256i serit8(int k) {             /* 8 şeritten ilk min(k, 8) tanesi açık (k >= 1) */
    return _mm256_loadu_si256((const __m256i *)(const void *)(SERIT + 8 - (k > 8 ? 8 : k)));
}
static inline __m256i serit4(int k) {             /* 4 geniş (64 bit) şeritten ilk min(k, 4) tanesi açık */
    return _mm256_cvtepi32_epi64(_mm_loadu_si128((const __m128i *)(const void *)(SERIT + 8 - (k > 4 ? 4 : k))));
}
static inline __m256i yukle8(const void *p) { return _mm256_loadu_si256((const __m256i *)p); }
static inline void sakla8(void *p, __m256i v) { _mm256_storeu_si256((__m256i *)p, v); }
static inline __m256i ex2v8(__m256i a) {          /* ex2v, 8 şerit: aynı formül, aynı 32 bit işlemler */
    const __m256i sifir = _mm256_setzero_si256();
    a = _mm256_min_epi32(a, sifir);
    const __m256i sf = _mm256_cmpgt_epi32(_mm256_set1_epi32(-(31 << 16) + 1), a);          /* a <= -(31 << 16) */
    const __m256i bb = _mm256_andnot_si256(sf, a), ip = _mm256_srai_epi32(bb, 16);
    const __m256i f = _mm256_and_si256(bb, _mm256_set1_epi32(0xFFFF));                     /* bb - ip * 65536 */
    const __m256i ei = _mm256_srli_epi32(f, 6), er = _mm256_and_si256(f, _mm256_set1_epi32(63));
    const __m256i e0 = _mm256_i32gather_epi32((const int *)(const void *)EX2T, ei, 4);
    const __m256i e1 = _mm256_i32gather_epi32((const int *)(const void *)(EX2T + 1), ei, 4);
    const __m256i ev = _mm256_add_epi32(e0, _mm256_srli_epi32(_mm256_mullo_epi32(_mm256_sub_epi32(e1, e0), er), 6));
    return _mm256_andnot_si256(sf, _mm256_srlv_epi32(ev, _mm256_sub_epi32(sifir, ip)));
}
static inline int32_t enb8(__m256i v) {           /* 8 işaretli şeridin en büyüğü */
    __m128i a = _mm_max_epi32(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
    a = _mm_max_epi32(a, _mm_shuffle_epi32(a, 0x4E)); a = _mm_max_epi32(a, _mm_shuffle_epi32(a, 0xB1));
    return _mm_cvtsi128_si32(a);
}
static inline int32_t enk8(__m256i v) {           /* 8 işaretli şeridin en küçüğü */
    __m128i a = _mm_min_epi32(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
    a = _mm_min_epi32(a, _mm_shuffle_epi32(a, 0x4E)); a = _mm_min_epi32(a, _mm_shuffle_epi32(a, 0xB1));
    return _mm_cvtsi128_si32(a);
}
static inline uint64_t top4(__m256i v) {          /* 4 geniş şeridin toplamı (mod 2^64) */
    __m128i a = _mm_add_epi64(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
    a = _mm_add_epi64(a, _mm_unpackhi_epi64(a, a));
    return (uint64_t)_mm_cvtsi128_si64(a);
}
#endif
static inline int has_pos(const Kume *K, int64_t pos) {   /* dallanmasız tarama (SIMD'ye uygun) */
    int f = 0;
    for (int r = 0; r < K->n; r++) f |= K->pos[r] == pos;
    return f;
}
/* Doğrulamalı aday (0.17; DGVT > 0). Tohum eşleşmesi bulunan aday, kümeye girmeden önce son 32 bazdaki hizalamasıyla
 * sınanır: m = aday kopya ile şimdiki konumun son 32 bazında eşleşen baz sayısı (tohumun ks bazı dahil). m < 0: sınanamadı
 * (dizinin ilk 31 bazı ya da çok yakın ters kopya): eski kural. m < DGVT: aday alınmaz. Alınan adayın isabet sayacı tohum
 * dışındaki bazlardan başlar (nh = (m - ks) DGNT / 4, nt = (32 - ks) DGNT / 4); ilk ağırlığının log2'si m > DGM0 ise
 * LWINIT + (m - DGM0) DGGAM (Q16; en çok DGLMAX). Küme doluyken aday, ağırlığı adayın ilk ağırlığından küçük en zayıf
 * işaretçinin yerine geçer. Ölçüm (0.16'nın -5'ine göre): chr21 -%0,50 ve %21 hızlı, fare chr19 -%0,43, 139 M baz insan -%0,85. */
static inline int pop64(uint64_t v) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcountll(v);
#else
    return pop32((uint32_t)v) + pop32((uint32_t)(v >> 32));
#endif
}
static inline int esit_say(uint64_t a, uint64_t b) {   /* eşit 2 bitlik grup sayısı; pop32(esit32(a, b)) ile aynı değer */
    const uint64_t x = a ^ b; return pop64(~(x | (x >> 1)) & 0x5555555555555555ULL);
}
static int DGVT = 0, DGNT = 2, DGM0 = 20;
static int32_t DGGAM = 19660, DGLMAX = -65536;
static uint64_t dg_c, dg_t; static int dg_v;      /* konum başına: son 32 baz (düz ve grup sırası çevrilmiş), geçerli mi */
static inline void dg_hazirla(int64_t i) {
    dg_v = DGVT && i >= 31;
    dg_c = dg_v ? pakk(i - 31, 32) : 0; dg_t = dg_v ? cevir_grup(dg_c) : 0;
}
static inline int dg_ileri(int64_t e) {            /* aday kopyanın son bazı e: [e-31..e] <-> [i-31..i] */
    return (dg_v && e >= 31) ? esit_say(dg_c, pakk(e - 31, 32)) : -1;
}
static inline int dg_ters(int64_t b, int64_t i) {  /* b = önceki k-mer'in başı: [b..b+31]'in tümleyeni <-> [i..i-31] */
    return (dg_v && b + 31 <= i) ? esit_say(dg_t, ~pakk(b, 32)) : -1;
}
/* ekle'nin ilk sınaması: 32 bazlık doğrulamadan geçemeyen aday alınmaz. Çağıran bunu "zaten kümede mi" taramasından önce sorar
 * (iki sınama da yan etkisiz; sıra sonucu değiştirmez, tarama çoğu aday için hiç koşmaz). */
static inline int dg_red(int m) { return DGVT && m >= 0 && m < DGVT; }
/* yeni işaretçi: yer varsa ekle; doluysa (REPL) ağırlığı adayın ilk ağırlığından (eski kuralda WINIT) küçük en zayıfın yerine koy */
static inline void ekle(Kume *K, int64_t pos, int fwd, const uint64_t *seq, int m, int ks) {
    /* çağıran, bu çağrıdan hemen önce has_pos(K, pos) == 0 olduğunu denetlemiştir (arada küme değişmez) */
    int32_t l0 = LWINIT; int nh0 = 0, nt0 = 0;
    if (DGVT && m >= 0) {
        if (m < DGVT) return;
        nt0 = (32 - ks) * DGNT / 4; nh0 = (m - ks) * DGNT / 4;
        if (m > DGM0) { const int64_t v = (int64_t)LWINIT + (int64_t)(m - DGM0) * DGGAM; l0 = v > DGLMAX ? DGLMAX : (int32_t)v; }
    }
    int r = K->n;
    if (r >= RMAX) {
        if (!REPL) return;
#ifdef VC_AVX2
        const int nn = K->n;                        /* en küçük l ve onu taşıyan ilk yuva: skaler taramayla aynı seçim */
        const __m256i enb = _mm256_set1_epi32(INT32_MAX);
        __m256i vmn = enb;
        for (int t = 0; t < nn; t += 8) vmn = _mm256_min_epi32(vmn, _mm256_blendv_epi8(enb, yukle8(K->l + t), serit8(nn - t)));
        const int32_t mn = enk8(vmn);
        if (mn >= l0) return;
        int b = 0;
        for (int t = 0; t < nn; t += 8) {
            const int bm = _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_and_si256(_mm256_cmpeq_epi32(yukle8(K->l + t), _mm256_set1_epi32(mn)), serit8(nn - t))));
            if (bm) { b = t + __builtin_ctz((unsigned)bm); break; }
        }
#else
        int b = 0; for (int t = 1; t < K->n; t++) if (K->l[t] < K->l[b]) b = t;
        if (K->l[b] >= l0) return;
#endif
        r = b;
    } else K->n++;
    K->pos[r] = pos; K->l[r] = l0; K->y[r] = 0; K->nh[r] = (uint32_t)nh0; K->nt[r] = (uint32_t)nt0;
    if (nt0) kq(K, r);
    else { K->lqh[r] = LQH0; K->lqm[r] = LQM0; K->q[r] = Q0; K->a3[r] = A30; K->b3[r] = B30; }
    K->vok[r] = 0;
    K->s[r] = (uint32_t)(fwd ? DZ(seq, pos) : 3 - DZ(seq, pos));
}

/* kümenin 4 baz üzerindeki (ölçeksiz) dağılımı: her işaretçi kendi tahminine q, diğerlerine (1-q)/3 verir.
 * D[t] = (bütün o'ların toplamı) - (t'yi tahmin edenlerin o'ları) + (t'yi tahmin edenlerin own'ları): dağınık yazma yok.
 * o = taban(v (65536-q) / 3) = v a3 + taban(v b3 / 3) (w = 3 a3 + b3): bölme yok. Sonuç eski kodla aynı. */
static int set_dist(Kume *K, uint64_t *D, int32_t *mx) {
    const int n = K->n;
    if (n == 0) return 0;
#ifdef VC_AVX2
    /* Skaler yolla aynı tamsayılar. D[t] = OT - O[t] + Y[t] yerine OT + G[t], G[t] = t'yi tahmin edenlerin (own - o) toplamı
     * (mod 2^64; gerçek değer negatif değil ve 2^64'ten küçük, sonuç aynı). n'den sonraki şeritler v = 0 ile katkısız. */
    {
        const __m256i enk = _mm256_set1_epi32(INT32_MIN);
        __m256i vmx = enk;
        for (int r = 0; r < n; r += 8) vmx = _mm256_max_epi32(vmx, _mm256_blendv_epi8(enk, yukle8(K->l + r), serit8(n - r)));
        const int32_t m = enb8(vmx);
        if (m != K->mc) {                           /* önbellek geçersiz: hepsini yeniden hesapla */
            const __m256i vm = _mm256_set1_epi32(m);
            for (int r = 0; r < n; r += 8) sakla8(K->v + r, ex2v8(_mm256_sub_epi32(yukle8(K->l + r), vm)));
        } else for (int r = 0; r < n; r += 8) {         /* yalnız yeni işaretçiler (vok = 0); 8'li tarama, çoğu adımda hiç yok */
            unsigned yb = (unsigned)_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_and_si256(_mm256_cmpeq_epi32(yukle8(K->vok + r), _mm256_setzero_si256()), serit8(n - r))));
            while (yb) { const int j = r + __builtin_ctz(yb); yb &= yb - 1; K->v[j] = ex2v(K->l[j] - m); }
        }
        const __m256i sifir = _mm256_setzero_si256(), ucte = _mm256_set1_epi64x(0xAAAAAAABll);
        const __m256i t1 = _mm256_set1_epi64x(1), t2 = _mm256_set1_epi64x(2), t3 = _mm256_set1_epi64x(3);
        __m256i ot = sifir, g0 = sifir, g1 = sifir, g2 = sifir, g3 = sifir, w0 = sifir, w1 = sifir, w2 = sifir, w3 = sifir;
        for (int r = 0; r < n; r += 4) {
            const __m256i v = _mm256_and_si256(_mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i *)(const void *)(K->v + r))), serit4(n - r));
            const __m256i q = _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i *)(const void *)(K->q + r)));
            const __m256i a3 = _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i *)(const void *)(K->a3 + r)));
            const __m256i b3 = _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i *)(const void *)(K->b3 + r)));
            const __m256i s = _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i *)(const void *)(K->s + r)));
            const __m256i own = _mm256_mul_epu32(v, q);
            const __m256i o = _mm256_add_epi64(_mm256_mul_epu32(v, a3), _mm256_srli_epi64(_mm256_mul_epu32(_mm256_mul_epu32(v, b3), ucte), 33));
            const __m256i g = _mm256_sub_epi64(own, o);
            const __m256i m0 = _mm256_cmpeq_epi64(s, sifir), m1 = _mm256_cmpeq_epi64(s, t1), m2 = _mm256_cmpeq_epi64(s, t2), m3 = _mm256_cmpeq_epi64(s, t3);
            ot = _mm256_add_epi64(ot, o);
            w0 = _mm256_add_epi64(w0, _mm256_and_si256(v, m0)); g0 = _mm256_add_epi64(g0, _mm256_and_si256(g, m0));
            w1 = _mm256_add_epi64(w1, _mm256_and_si256(v, m1)); g1 = _mm256_add_epi64(g1, _mm256_and_si256(g, m1));
            w2 = _mm256_add_epi64(w2, _mm256_and_si256(v, m2)); g2 = _mm256_add_epi64(g2, _mm256_and_si256(g, m2));
            w3 = _mm256_add_epi64(w3, _mm256_and_si256(v, m3)); g3 = _mm256_add_epi64(g3, _mm256_and_si256(g, m3));
        }
        const uint64_t OT = top4(ot), W0 = top4(w0), W1 = top4(w1), W2_ = top4(w2), W3 = top4(w3);
        D[0] = OT + top4(g0); D[1] = OT + top4(g1); D[2] = OT + top4(g2); D[3] = OT + top4(g3);
        uint64_t tot = W0 + W1 + W2_ + W3, wm = W0;
        wm = W1 > wm ? W1 : wm; wm = W2_ > wm ? W2_ : wm; wm = W3 > wm ? W3 : wm;
        *mx = (int32_t)((wm << 16) / tot);                          /* Q16 */
        return 1;
    }
#else
    int32_t m = K->l[0];
    for (int r = 1; r < n; r++) m = K->l[r] > m ? K->l[r] : m;
    const int onb = m == K->mc;                    /* en büyük l değişmedi: önbellekteki v aynı tamsayı */
    uint64_t W0 = 0, W1 = 0, W2_ = 0, W3 = 0, O0 = 0, O1 = 0, O2 = 0, O3 = 0, Y0 = 0, Y1 = 0, Y2 = 0, Y3 = 0, OT = 0;
    uint32_t *restrict kv = K->v; const uint32_t *restrict kvok = K->vok, *restrict ks = K->s;
    const int32_t *restrict kl = K->l; const uint32_t *restrict kqq = K->q, *restrict ka3 = K->a3, *restrict kb3 = K->b3;
    const uint32_t *restrict e2 = EX2T;
    if (!onb) for (int r = 0; r < n; r++) {          /* önbellek geçersiz: hepsini yeniden hesapla */
        int32_t a = kl[r] - m; a = a > 0 ? 0 : a; uint32_t sf = a <= -(31 << 16); int32_t bb = sf ? 0 : a, ip = bb >> 16;
        uint32_t f = (uint32_t)(bb - ip * 65536), ei = f >> 6, er = f & 63;
        uint32_t ev = e2[ei] + (((e2[ei + 1] - e2[ei]) * er) >> 6);
        kv[r] = sf ? 0 : ev >> (uint32_t)(-ip);
    } else for (int r = 0; r < n; r++) if (!kvok[r]) kv[r] = ex2v(kl[r] - m);   /* yalnız yeni işaretçiler */
    for (int r = 0; r < n; r++) {
        uint32_t v = kv[r];                                   /* Q30, en büyüğü 2^30 */
        uint64_t own = (uint64_t)v * kqq[r], o = (uint64_t)v * ka3[r] + (((uint64_t)(v * kb3[r]) * 0xAAAAAAABu) >> 33);
        int s = ks[r];
        OT += o;
        W0 += s == 0 ? v : 0; W1 += s == 1 ? v : 0; W2_ += s == 2 ? v : 0; W3 += s == 3 ? v : 0;
        O0 += s == 0 ? o : 0; O1 += s == 1 ? o : 0; O2 += s == 2 ? o : 0; O3 += s == 3 ? o : 0;
        Y0 += s == 0 ? own : 0; Y1 += s == 1 ? own : 0; Y2 += s == 2 ? own : 0; Y3 += s == 3 ? own : 0;
    }
    D[0] = OT - O0 + Y0; D[1] = OT - O1 + Y1; D[2] = OT - O2 + Y2; D[3] = OT - O3 + Y3;
    uint64_t tot = W0 + W1 + W2_ + W3, wm = W0;
    wm = W1 > wm ? W1 : wm; wm = W2_ > wm ? W2_ : wm; wm = W3 > wm ? W3 : wm;
    *mx = (int32_t)((wm << 16) / tot);                          /* Q16 */
    return 1;
#endif
}
#define SIL 2358                                                 /* ln(9999), Q8: p 1e-4 .. 1-1e-4 */
static inline int32_t set_in(const uint64_t *D, int node) {
    uint64_t a = 0, b = 0;
    for (int s = 0; s < 4; s++) { if (LM[node][1] >> s & 1) a += D[s]; else if (LM[node][0] >> s & 1) b += D[s]; }
    if (!a) return -SIL;
    if (!b) return SIL;
    int32_t v = (int32_t)rsh64((int64_t)(lg2(a) - lg2(b)) * LN2Q16, 24);
    return v > SIL ? SIL : v < -SIL ? -SIL : v;
}
/* kaçıran işaretçi için ±1, ±2 kaydırılmış hizaları dene: son 8 baz tutuyorsa oraya geç (indel).
 * 8 bazlık karşılaştırma tek 16 bitlik karşılaştırma (paketli dizi): ileri için q-8..q-1 = i-7..i (son8),
 * ters için q+1..q+8 = tümleyen(i, i-1, .., i-7) (tson8). Sonuç eski bayt bayt döngüyle aynı. */
static int try_shift(Kume *K, int r, int fwd, int64_t i, uint32_t son8, uint32_t tson8) {
    static const int SH[4] = {1, -1, 2, -2};
    for (int a = 0; a < 4; a++) {
        int64_t q = K->pos[r] + SH[a];
        if (fwd) { if (q - 8 < 0 || q > i || pak8(q - 8) != son8) continue; }
        else     { if (q < 0 || q + 8 > i || pak8(q + 1) != tson8) continue; }
        if (!has_pos(K, q)) { K->pos[r] = q; K->y[r] = 0; return 1; }
    }
    return 0;
}
/* try_shift'in ucuz ön elemesi. Dört kaydırmanın (+1, -1, +2, -2) 8 bazlık pencereleri 12 bazlık tek pencereye sığar:
 * ileri için p-10..p+1, ters için p-1..p+10 (p = işaretçinin yeni konumu). Hiçbiri son 8 bazla tutmuyorsa (olağan durum)
 * try_shift de hiçbir şey yapmadan 0 döner; biri tutuyorsa ya da pencere sınıra yakınsa karar try_shift'e kalır (1). */
#ifndef VC_AVX2
static inline int ts_olasi(int64_t p, int fwd, int64_t i, uint32_t son8, uint32_t tson8) {
    if (fwd) {
        if (p < 10 || p + 2 > i) return 1;
        const uint64_t X = pakk(p - 10, 12);
        return (((uint32_t)X & 0xFFFF) == son8) | (((uint32_t)(X >> 2) & 0xFFFF) == son8) |
               (((uint32_t)(X >> 6) & 0xFFFF) == son8) | (((uint32_t)(X >> 8) & 0xFFFF) == son8);
    }
    if (p < 2 || p + 10 > i) return 1;
    const uint64_t X = pakk(p - 1, 12);
    return (((uint32_t)X & 0xFFFF) == tson8) | (((uint32_t)(X >> 2) & 0xFFFF) == tson8) |
           (((uint32_t)(X >> 6) & 0xFFFF) == tson8) | (((uint32_t)(X >> 8) & 0xFFFF) == tson8);
}
#endif
/* kodlanan baz x'e göre ağırlıkları güncelle (log2 alanında: l <- RG*l + log2 q), normalize et, ilerlet, kötüleşeni bırak.
 * 64 bitlik çarpım-kaydırmalar 32 bitte (eşit): RG*l = RG*lh*2^16 + RG*ll, ll = l mod 2^16 (0..65535). */
static void set_upd(Kume *K, int fwd, const uint64_t *seq, int x, int64_t i, uint32_t son8, uint32_t tson8) {
    const int n = K->n;
    if (!n) return;
    int32_t m = INT32_MIN;
    int seyrek = 0;
    ZBAS();
    const uint32_t rg = (uint32_t)RG, rb = (uint32_t)RBETA;
#ifdef VC_AVX2
    {   /* skaler döngünün aynısı, 8 şerit. n'den sonraki şeritler de hesaplanıp yazılır: o yuvaların pos dışındaki alanları
         * yeni işaretçi eklenirken baştan yazılır, okunmaz; en büyük l ve "seyrek" yalnız ilk n şeritten. */
        const __m256i vx = _mm256_set1_epi32(x), vrg = _mm256_set1_epi32((int32_t)rg), vrb = _mm256_set1_epi32((int32_t)rb);
        const __m256i c16 = _mm256_set1_epi32(0xFFFF), yuv = _mm256_set1_epi32(32768), c64k = _mm256_set1_epi32(65536);
        const __m256i bir = _mm256_set1_epi32(1), clq = _mm256_set1_epi32(LQT - 1), uc = _mm256_set1_epi32(43691);
        const __m256i enk = _mm256_set1_epi32(INT32_MIN);
        __m256i vm = enk, vsey = _mm256_setzero_si256();
        for (int r = 0; r < n; r += 8) {
            const __m256i mk = serit8(n - r);
            const __m256i hit = _mm256_cmpeq_epi32(yukle8(K->s + r), vx);
            sakla8(K->kac + r, _mm256_andnot_si256(hit, bir));
            const __m256i l0 = yukle8(K->l + r), lh = _mm256_srai_epi32(l0, 16), ll = _mm256_and_si256(l0, c16);
            const __m256i l = _mm256_add_epi32(_mm256_add_epi32(_mm256_mullo_epi32(vrg, lh), _mm256_srli_epi32(_mm256_add_epi32(_mm256_mullo_epi32(vrg, ll), yuv), 16)),
                                               _mm256_blendv_epi8(yukle8(K->lqm + r), yukle8(K->lqh + r), hit));
            sakla8(K->l + r, l);
            const __m256i y0 = yukle8(K->y + r), yh = _mm256_srai_epi32(y0, 16), yl = _mm256_and_si256(y0, c16);
            sakla8(K->y + r, _mm256_add_epi32(_mm256_add_epi32(_mm256_mullo_epi32(vrb, yh), _mm256_srli_epi32(_mm256_add_epi32(_mm256_mullo_epi32(vrb, yl), yuv), 16)),
                                             _mm256_andnot_si256(hit, c64k)));
            __m256i nt = yukle8(K->nt + r), nh = yukle8(K->nh + r);
            const __m256i yari = _mm256_cmpeq_epi32(nt, c16);
            nt = _mm256_add_epi32(_mm256_blendv_epi8(nt, _mm256_srli_epi32(nt, 1), yari), bir);
            nh = _mm256_sub_epi32(_mm256_blendv_epi8(nh, _mm256_srli_epi32(nh, 1), yari), hit);        /* + (isabet ? 1 : 0) */
            sakla8(K->nt + r, nt); sakla8(K->nh + r, nh);
            vsey = _mm256_or_si256(vsey, _mm256_and_si256(_mm256_cmpgt_epi32(nt, clq), mk));           /* nt >= LQT */
            const __m256i ld = _mm256_i32gather_epi32((const int *)LGD, _mm256_min_epu32(nt, clq), 4);
            const __m256i lqh = _mm256_sub_epi32(_mm256_i32gather_epi32((const int *)LGA, _mm256_min_epu32(nh, clq), 4), ld);
            sakla8(K->lqh + r, lqh);
            sakla8(K->lqm + r, _mm256_sub_epi32(_mm256_i32gather_epi32((const int *)LGM, _mm256_min_epu32(_mm256_sub_epi32(nt, nh), clq), 4), ld));
            const __m256i q = _mm256_srli_epi32(ex2v8(lqh), 14), w = _mm256_sub_epi32(c64k, q);
            const __m256i a3 = _mm256_srli_epi32(_mm256_mullo_epi32(w, uc), 17);        /* taban(w / 3), w <= 65536 (43691 = tavan(2^17 / 3)) */
            sakla8(K->q + r, q); sakla8(K->a3 + r, a3); sakla8(K->b3 + r, _mm256_sub_epi32(w, _mm256_add_epi32(a3, _mm256_add_epi32(a3, a3))));
            vm = _mm256_max_epi32(vm, _mm256_blendv_epi8(enk, l, mk));
        }
        m = enb8(vm); seyrek = !_mm256_testz_si256(vsey, vsey);
    }
#else
    {   /* SIMD'ye uygun: dallanma yok, tablolar dizinle; restrict: diziler birbiriyle ve tablolarla örtüşmez */
        const uint32_t *restrict ks = K->s; uint32_t *restrict kac = K->kac;
        int32_t *restrict kl = K->l, *restrict ky = K->y, *restrict klqh = K->lqh, *restrict klqm = K->lqm;
        uint32_t *restrict knt = K->nt, *restrict knh = K->nh;
        uint32_t *restrict kqq = K->q, *restrict ka3 = K->a3, *restrict kb3 = K->b3;
        const int32_t *restrict lga = LGA, *restrict lgd = LGD, *restrict lgm = LGM;
        const uint32_t *restrict e2 = EX2T;
        for (int r = 0; r < n; r++) {
            int hit = ks[r] == (uint32_t)x;
            kac[r] = (uint32_t)!hit;
            int32_t l = kl[r], lh = l >> 16; uint32_t ll = (uint32_t)(l - lh * 65536);
            l = (int32_t)rg * lh + (int32_t)((rg * ll + 32768u) >> 16) + (hit ? klqh[r] : klqm[r]);
            kl[r] = l;
            int32_t y = ky[r], yh = y >> 16; uint32_t yl = (uint32_t)(y - yh * 65536);
            ky[r] = (int32_t)rb * yh + (int32_t)((rb * yl + 32768u) >> 16) + (hit ? 0 : 65536);
            uint32_t nt = knt[r], nh = knh[r];
            uint32_t yari = nt == 65535;
            nt = (yari ? nt >> 1 : nt) + 1; nh = (yari ? nh >> 1 : nh) + (uint32_t)hit;
            knt[r] = nt; knh[r] = nh;
            seyrek |= nt >= LQT;
            uint32_t ntc = nt < LQT ? nt : LQT - 1, nhc = nh < LQT ? nh : LQT - 1, nmc = nt - nh < LQT ? nt - nh : LQT - 1;
            int32_t ld = lgd[ntc], lqh = lga[nhc] - ld;
            klqh[r] = lqh; klqm[r] = lgm[nmc] - ld;
            /* ex2v satır içi (aynı formül) */
            int32_t a = lqh > 0 ? 0 : lqh; uint32_t sf = a <= -(31 << 16); int32_t bb = sf ? 0 : a, ip = bb >> 16;
            uint32_t f = (uint32_t)(bb - ip * 65536), ei = f >> 6, er = f & 63;
            uint32_t ev = e2[ei] + (((e2[ei + 1] - e2[ei]) * er) >> 6);
            uint32_t q = (sf ? 0 : ev >> (uint32_t)(-ip)) >> 14, w = 65536 - q, a3 = (uint32_t)(((uint64_t)w * 0xAAAAAAABu) >> 33);
            kqq[r] = q; ka3[r] = a3; kb3[r] = w - 3 * a3;
            m = l > m ? l : m;
        }
    }
#endif
    if (seyrek) for (int r = 0; r < n; r++) if (K->nt[r] >= LQT) kq(K, r);   /* çok yaşlı işaretçiler: tam hesap */
    ZBIT(0);
    uint64_t S = 0;
#ifdef VC_AVX2
    {
        const __m256i vmm = _mm256_set1_epi32(m);
        __m256i vs = _mm256_setzero_si256();
        for (int r = 0; r < n; r += 8) {
            const __m256i v = _mm256_and_si256(ex2v8(_mm256_sub_epi32(yukle8(K->l + r), vmm)), serit8(n - r));
            sakla8(K->v + r, v);
            vs = _mm256_add_epi64(vs, _mm256_add_epi64(_mm256_cvtepu32_epi64(_mm256_castsi256_si128(v)), _mm256_cvtepu32_epi64(_mm256_extracti128_si256(v, 1))));
        }
        S = top4(vs);
    }
#else
    {
        const int32_t *restrict kl = K->l; uint32_t *restrict kv = K->v; const uint32_t *restrict e2 = EX2T;
        for (int r = 0; r < n; r++) {
            int32_t a = kl[r] - m; a = a > 0 ? 0 : a; uint32_t sf = a <= -(31 << 16); int32_t bb = sf ? 0 : a, ip = bb >> 16;
            uint32_t f = (uint32_t)(bb - ip * 65536), ei = f >> 6, er = f & 63;
            uint32_t ev = e2[ei] + (((e2[ei + 1] - e2[ei]) * er) >> 6), v = sf ? 0 : ev >> (uint32_t)(-ip);
            kv[r] = v; S += v;
        }
    }
#endif
    int32_t L = m + lg2(S) - (30 << 16);
    K->mc = m - L;
    ZBIT(1);
    int k = 0;
    const int64_t adim = fwd ? 1 : -1;
    for (int r = 0; r < n; r++) K->l[r] -= L;       /* ayrı geçiş: l[r]'ye aşağıda yalnız kendi sırasında bakılır (sonuç aynı) */
#ifdef VC_AVX2
    /* Ön geçiş (4'lü geniş şeritler): her işaretçi için (a) kaydırma denenecek mi: try_shift'in koşulu ve ts_olasi'nin pencere
     * ön elemesi; (b) bırakılacak mı. İkisi de işaretçinin kendi yuvasındaki değerlere bağlıdır ve önceki sıralar o yuvaya yazmaz;
     * bu yüzden döngüden önce hesaplanan sonuç döngü içindekiyle aynıdır. Pencere tek 64 bitlik hizasız okumayla gelir (küçük uçlu
     * bellek düzeni; bu yol yalnız x86'da derlenir). Hiçbir işaretçi için kaydırma ya da bırakma yoksa (olağan durum) döngünün
     * yaptığı tek iş konumu ilerletmek ve yeni tahmin bazını okumaktır: hızlı yol. Değilse aşağıdaki özgün döngü koşar. */
    uint32_t tsb[RCAP / 32];
    {
        const __m256i sifir = _mm256_setzero_si256(), vad = _mm256_set1_epi64x(adim), vi = _mm256_set1_epi64x(i);
        const __m256i vrlim = _mm256_set1_epi64x(RLIM), vlmin1 = _mm256_set1_epi64x((int64_t)LMIN + 1), vindt = _mm256_set1_epi64x(IND_T);
        const __m256i c16 = _mm256_set1_epi64x(0xFFFF), vson = _mm256_set1_epi64x(fwd ? son8 : tson8), uc = _mm256_set1_epi64x(3);
        const __m256i alt = _mm256_set1_epi64x(fwd ? 10 : 2), ust = _mm256_set1_epi64x(fwd ? 2 : 10), kay = _mm256_set1_epi64x(fwd ? 10 : 1);
        const int ind = USE_INDEL ? 15 : 0;
        const __m256i dizin = _mm256_setr_epi32(0, 2, 4, 6, 0, 0, 0, 0);
        __m256i vdrop = sifir; int tsvar = 0;
        for (int r = 0; r < n; r += 32) tsb[r >> 5] = 0;
        for (int r = 0; r < n; r += 4) {
            const __m256i mk = serit4(n - r);
            const __m256i p = _mm256_add_epi64(yukle8(K->pos + r), vad);
            const __m256i y4 = _mm256_cvtepi32_epi64(_mm_loadu_si128((const __m128i *)(const void *)(K->y + r)));
            const __m256i l4 = _mm256_cvtepi32_epi64(_mm_loadu_si128((const __m128i *)(const void *)(K->l + r)));
            const __m256i kc = _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i *)(const void *)(K->kac + r)));
            const __m256i neg = _mm256_cmpgt_epi64(sifir, p);
            vdrop = _mm256_or_si256(vdrop, _mm256_and_si256(mk, _mm256_or_si256(_mm256_or_si256(_mm256_cmpgt_epi64(y4, vrlim), neg), _mm256_cmpgt_epi64(vlmin1, l4))));
            const __m256i kosul = _mm256_andnot_si256(neg, _mm256_and_si256(_mm256_cmpgt_epi64(y4, vindt), _mm256_cmpgt_epi64(kc, sifir)));
            const __m256i sinir = _mm256_or_si256(_mm256_cmpgt_epi64(alt, p), _mm256_cmpgt_epi64(_mm256_add_epi64(p, ust), vi));
            const __m256i s0 = _mm256_sub_epi64(p, kay), s = _mm256_and_si256(_mm256_andnot_si256(_mm256_cmpgt_epi64(sifir, s0), s0), mk);
            const __m256i X = _mm256_srlv_epi64(_mm256_i64gather_epi64((const long long *)(const void *)W2, _mm256_srli_epi64(s, 2), 1),
                                                _mm256_slli_epi64(_mm256_and_si256(s, uc), 1));
            /* Yeni tahmin bazı: p >= 0 ise p - s en çok 10, yani p'deki baz X'in içinde. Doğrudan K->s'ye yazılır: aşağıdaki özgün
             * döngü koşarsa K->s'yi okumaz, tuttuğu her işaretçininkini yeniden yazar (p < 0 ya da boş şerit: değer kullanılmaz). */
            __m256i bz = _mm256_and_si256(_mm256_srlv_epi64(X, _mm256_slli_epi64(_mm256_sub_epi64(p, s), 1)), uc);
            if (!fwd) bz = _mm256_sub_epi64(uc, bz);
            _mm_storeu_si128((__m128i *)(void *)(K->s + r), _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(bz, dizin)));
            const __m256i tut = _mm256_or_si256(_mm256_or_si256(_mm256_cmpeq_epi64(_mm256_and_si256(X, c16), vson), _mm256_cmpeq_epi64(_mm256_and_si256(_mm256_srli_epi64(X, 2), c16), vson)),
                                                _mm256_or_si256(_mm256_cmpeq_epi64(_mm256_and_si256(_mm256_srli_epi64(X, 6), c16), vson), _mm256_cmpeq_epi64(_mm256_and_si256(_mm256_srli_epi64(X, 8), c16), vson)));
            const int b = _mm256_movemask_pd(_mm256_castsi256_pd(_mm256_and_si256(_mm256_and_si256(kosul, _mm256_or_si256(sinir, tut)), mk))) & ind;
            tsb[r >> 5] |= (uint32_t)b << (r & 31);
            tsvar |= b;
        }
        if (!tsvar && _mm256_testz_si256(vdrop, vdrop)) {       /* hızlı yol */
            for (int r = 0; r < n; r++) K->pos[r] += adim;
            for (int r = 0; r < n; r++) K->vok[r] = 1;
            ZBIT(2);
            return;
        }
    }
#endif
    for (int r = 0; r < n; r++) {
        K->pos[r] += adim;
#ifdef VC_AVX2
        if (tsb[r >> 5] >> (r & 31) & 1) try_shift(K, r, fwd, i, son8, tson8);
#else
        if (USE_INDEL && K->y[r] > IND_T && K->pos[r] >= 0 && K->kac[r] && ts_olasi(K->pos[r], fwd, i, son8, tson8)) try_shift(K, r, fwd, i, son8, tson8);
#endif
        if (K->y[r] <= RLIM && K->pos[r] >= 0 && K->l[r] > LMIN) {
            if (k != r) {
                K->pos[k] = K->pos[r]; K->l[k] = K->l[r]; K->y[k] = K->y[r]; K->lqh[k] = K->lqh[r]; K->lqm[k] = K->lqm[r];
                K->q[k] = K->q[r]; K->a3[k] = K->a3[r]; K->b3[k] = K->b3[r]; K->v[k] = K->v[r]; K->nh[k] = K->nh[r]; K->nt[k] = K->nt[r];
            }
            K->vok[k] = 1;
            K->s[k] = (uint32_t)(fwd ? DZ(seq, K->pos[k]) : 3 - DZ(seq, K->pos[k]));
            k++;
        }
    }
    K->n = k;
    ZBIT(2);
}

/* Dizi önbelleğe sığmayacak kadar uzunsa (ONAL_DIZI_N baz ve üstü), tohum dizininden okunan adayların dizideki yerleri önceden
 * istenir: doğrulama, ters-tümleyen güncellemesi ve eşleşme modelleri bittikten sonra yapılır, veri o arada gelir. Yalnız süre
 * değişir; adayların sırası ve sonucu aynıdır. */
#define ONAL_DIZI_N ((uint64_t)1 << 22)
static double T0;
static void ilerleme(uint64_t i, uint64_t n, const char *ne) {
    if (SESSIZ) return;
    double t = simdi() - T0, hiz = i / (t > 0 ? t : 1e-9);
    char ek[80] = "";                    /* sıkıştırırken o ana dek yazılan bayt (bölge bölge maliyet profili için; yalnız bilgi) */
    if (ne[0] == 'c' && fo) snprintf(ek, sizeof ek, "  out %lld bytes i=%llu", (long long)ftell(fo), (unsigned long long)i);
    fprintf(stderr, "%s %5.1f%%  %.1f/%.1f M bases  %.2f M bases/s  elapsed %.1f min  left ~%.1f min%s%s",
            ne, 100.0 * i / n, i / 1e6, n / 1e6, hiz / 1e6, t / 60, (n - i) / hiz / 60, ek, isatty(2) ? "   \r" : "\n");
}

/* Bağlam kovalarının önceden istenmesi: bundan kısa dizide istekler küme güncellemelerinin arasına yayılır, uzun dizide hepsi karma
 * döngüsünde verilir. Ölçülen (Ryzen 7 8845HS, seviye 4, yaymanın kapatılması): 4,6 M baz +%6, 40 M baz -%2, bütün genomun tablo
 * boylarıyla -%6 süre. Yalnız ipucu sırası: dosyalar aynı. (-DYAY_N=0 ya da büyük bir değer: tek yolu sınamak için.) */
#ifndef YAY_N
#define YAY_N ((uint64_t)1 << 25)
#endif
static void run(int mode, uint64_t *seq, uint64_t n, int ir, int rm) {
    W2 = seq;                                      /* paketli kopya dizinin kendisi: düzen aynı (2 bit/baz, baz i kelime i/32'de), okunan her
                                                      pencere o ana kadar kodlanmış bazlarda kalır (açarken dizi baz baz dolar) */
    uint64_t h = 0, rc = 0;
    int64_t fptr = 0, rptr = 0; int flen = 0, rlen = 0;
    const uint64_t mML = ((uint64_t)1 << (2 * ML)) - 1;
    Bucket *bk[NM];
    int32_t in[NIN], in2[NMX + 1], xn[NNI], hh[NHM], hi2[NHM], xmax = 0;
    const int oz_yerel = OZ & OZ_YEREL, oz_hata = OZ & OZ_HATA, oz_hat2 = OZ & OZ_HAT2, oz_gck = OZ & OZ_GCK,
              oz_wfh = OZ & OZ_WFH, oz_aph = OZ & OZ_APH, oz_ap1 = OZ & OZ_AP1, oz_ap2g = OZ & OZ_AP2G, oz_ap3 = OZ & OZ_AP3,
              oz_hat = OZ & (OZ_HATA | OZ_HAT2 | OZ_WFH | OZ_APH | OZ_AP1), oz_gc = OZ & (OZ_GCK | OZ_AP1 | OZ_AP2G);
    int32_t ehat = 26214, ehk = 26214, gcw = 26870;     /* hata ortalamaları (0,4) ve GC oranı (0,41), Q16 */
    for (int k = NIN0; k < NIN; k++) in[k] = 0;
    const int oz_xcm = OZ & OZ_XCM, oz_kod = OZ & OZ_KOD;
    const int gir = oz_kod ? 2 : oz_yerel ? 1 : 0;       /* karıştırıcı girdi sayısı: NIN, NIN1 ya da NIN0 */
    int i3 = 0;                                          /* i mod 3 */
    for (int a = 0; a < 2; a++) for (int c = 0; c < 5 * 8 * 16; c++) XM[a][c][0] = XM[a][c][1] = XM[a][c][2] = 32768;
    uint16_t *xp1 = XM[0][0], *xp2 = XM[1][0];
    uint64_t kh[NM], irh[NM];
    const int yay = n < (uint64_t)YAY_N;                 /* kova istekleri yayılsın mı */
    for (int m = 0; m < NM; m++) kh[m] = kova_karma(m, 0);
    uint64_t adim = n / 1000 + 1, sonraki = adim;     /* binde bir: büyük dizide izleyici dakikada birkaç satır görür */
    KF.n = KR.n = 0; KF.mc = KR.mc = INT32_MIN;
    const int onal_dizi = n >= ONAL_DIZI_N;
    for (uint64_t i = 0; i < n; i++) {
        if (i == sonraki) { ilerleme(i, n, mode ? "decompressing" : "compressing"); sonraki += adim; }
        uint64_t DF[4], DR[4]; int32_t mxf = 0, mxr = 0;
        ZBAS();
        int af = rm ? set_dist(&KF, DF, &mxf) : 0;
        int ar = rm ? set_dist(&KR, DR, &mxr) : 0;
        int32_t nf12 = NF * 4096 / RMAX, nr12 = NR * 4096 / RMAX;
        ZBIT(3);
        for (int m = 0; m < NM; m++) bk[m] = kova_al(m, kh[m]);
        int psf = flen ? DZ(seq, fptr) : -1;
        int psr = rlen ? 3 - DZ(seq, rptr) : -1;
        int okf = psf >= 0, okr = psr >= 0;
        int lbf = flen ? ((flen - ML) >> 3) : 0; if (lbf > 15) lbf = 15;
        int lbr = rlen ? ((rlen - ML) >> 3) : 0; if (lbr > 15) lbr = 15;
        int node = 0, d = 0, sym = mode == 0 ? DZ(seq, i) : -1;
        const int hl4 = ehat < HAE[0] ? 0 : ehat < HAE[1] ? 1 : ehat < HAE[2] ? 2 : 3;      /* uzun pencereli hata sınıfı */
        const int hk4 = ehk < HAE2[0] ? 0 : ehk < HAE2[1] ? 1 : ehk < HAE2[2] ? 2 : 3;     /* kısa pencereli hata sınıfı */
        const int gcq = gcw < GCE[0] ? 0 : gcw < GCE[1] ? 1 : gcw < GCE[2] ? 2 : 3;        /* yerel GC sınıfı */
        const unsigned yc1 = (unsigned)(h & 3), yc2 = (unsigned)(h & 15), yc3 = (unsigned)(h & 63);
        if (oz_xcm) {
            int xsf = 4, xsr = 4, xlf = 0, xlr = 0; int32_t lof = INT32_MIN, lor = INT32_MIN;
            if (af) { x_tepe(DF, &xsf, &lof); xlf = x_duzey(lof); }
            if (ar) { x_tepe(DR, &xsr, &lor); xlr = x_duzey(lor); }
            const int ileri = lof >= lor;
            xp1 = XM[0][((ileri ? xsf : xsr) * 8 + (ileri ? xlf : xlr)) * 16 + (int)(h & 15)];
            xp2 = XM[1][((ileri ? xsr : xsf) * 8 + (ileri ? xlr : xlf)) * 16 + (int)(h & 15)];
        }
        int kds = 0; uint16_t *kdp[NKD];
        if (oz_kod) {
            int hip = 0;
            for (int q = 1; q < KDS; q++) if (KDPU[q] < KDPU[hip]) hip = q;
            kds = kd_sinif(hip, i3);
            for (int k = 0; k < NKD; k++) kdp[k] = KDT[k][((uint64_t)kds << (2 * KDO[k])) + (h & (((uint64_t)1 << (2 * KDO[k])) - 1))];
        }
        ZBIT(4);
        for (;;) {
            for (int m = 0; m < NM; m++) in[m] = ST16[bk[m]->p[node] >> 4];
            int ebf = okf ? pbit[psf][d] : 0, ebr = okr ? pbit[psr][d] : 0;
            in[NM] = okf ? (ebf ? 1 : -1) * ST16[MPF[lbf][node] >> 4] : 0;
            in[NM + 1] = okr ? (ebr ? 1 : -1) * ST16[MPR[lbr][node] >> 4] : 0;
            in[NM + 2] = 64;                                                    /* 0,25 */
            in[NM + 3] = af ? set_in(DF, node) : 0;
            in[NM + 4] = ar ? set_in(DR, node) : 0;
            uint16_t *yp[NYE] = {&YL0a[node], &YL0b[node], &YL1[yc1][node], &YL2[yc2][node], &YL3[yc3][node]};
            if (oz_yerel) for (int k = 0; k < NYE; k++) in[NIN0 + k] = YR[k] ? ST16[*yp[k] >> 4] : 0;
            if (oz_xcm) { in[NIN0 + NYE] = ST16[xp1[node] >> 4]; in[NIN0 + NYE + 1] = ST16[xp2[node] >> 4]; }
            if (oz_kod) for (int k = 0; k < NKD; k++) in[NIN1 + k] = ST16[kdp[k][node] >> 4];
            int ws = ((node * 3 + (okf ? (flen < 32 ? 1 : 2) : 0)) * 2 + okr) * 3 + (af ? (mxf > 49152 ? 2 : 1) : 0);
            if (oz_hat2) ws = ws * 4 + hk4;
            const int wfi = oz_wfh ? node * 4 + hl4 : node;
            int32_t dk[NMX] = {0, 0, 0}, pk[NMX] = {0, 0, 0}; int wk[NMX] = {ws, 0, 0};
            dk[0] = dot_g(W[ws], in, gir); pk[0] = sq(dk[0]);
            int32_t dot = dk[0];
            if (MX > 1) {
                int hi = 0;
                for (int m = NM - 1; m >= 0; m--) if (bk[m]->n[node]) { hi = m; break; }
                int nn = bk[hi]->n[node];
                int ci = hi < 5 ? 0 : hi - 4, nb = nn <= 1 ? 0 : nn == 2 ? 1 : nn <= 5 ? 2 : 3;
                wk[1] = (node * 8 + ci) * 4 + nb;
                if (oz_hata) wk[1] = wk[1] * 4 + hl4;
                dk[1] = dot_g(W1[wk[1]], in, gir); pk[1] = sq(dk[1]);
            }
            if (MX > 2) {
                wk[2] = node * 16 + (int)(h & 15);
                if (oz_gck) wk[2] = wk[2] * 4 + gcq;
                dk[2] = dot_g(W2m[wk[2]], in, gir); pk[2] = sq(dk[2]);
            }
            if (MX > 1) {
                for (int k = 0; k < MX; k++) in2[k] = dk[k] > 5120 ? 5120 : dk[k] < -5120 ? -5120 : dk[k];
                in2[MX] = 64;
                dot = dot_q8(WF[wfi], in2, MX + 1);
            }
            if (NN) {                                       /* girdiler Q12 */
                int q = 0;
                for (int j = 0; j < NIN0; j++) xn[q++] = in[j] * 4;   /* yerel bileşim girdileri ağa verilmez (ölçüldü: katkısı yok) */
                for (int m = 0; m < NM; m++) xn[q++] = CNT12[bk[m]->n[node]];
                xn[q++] = okf ? (flen > 64 ? 4096 : flen * 64) : 0; xn[q++] = okr ? (rlen > 64 ? 4096 : rlen * 64) : 0;
                xn[q++] = af ? mxf >> 4 : 0; xn[q++] = ar ? mxr >> 4 : 0;
                xn[q++] = nf12; xn[q++] = nr12;
                xn[q++] = node == 0 ? 4096 : 0; xn[q++] = node == 1 ? 4096 : 0; xn[q++] = node == 2 ? 4096 : 0;
                xn[q++] = dot > 16383 ? 32766 : dot < -16383 ? -32766 : dot * 2; xn[q++] = 4096;
                while (q < NNI) xn[q++] = 0;
                xmax = 0;
                for (int t = 0; t < NNI; t++) { int32_t a = xn[t] < 0 ? -xn[t] : xn[t]; if (a > xmax) xmax = a; }
                int64_t on = (int64_t)VH[NHM] * 4096;
                for (int j = 0; j < NH; j++) {
                    int64_t s = 0;
                    for (int t = 0; t < NNI; t++) s += (int64_t)WH[j][t] * xn[t];
                    int32_t z = (int32_t)rsh64(s, 24);                          /* Q12 */
                    int32_t iv = inv1(z < 0 ? -z : z);                          /* 1/(1+|z|), Q24 */
                    hh[j] = (int32_t)rsh64((int64_t)z * iv, 24);                /* softsign, Q12 */
                    hi2[j] = (int32_t)rsh64((int64_t)iv * iv, 24);              /* 1/(1+|z|)^2, Q24 */
                    on += (int64_t)VH[j] * hh[j];
                }
                dot += (int32_t)rsh64(on, 28);
            }
            int32_t pm = sq(dot), pr = pm;
            int c1 = 0, c2 = 0, c3 = 0, j1 = 0, w1 = 0;
            if (USE_SSE) {                                  /* SSE: son olasılığı küçük bağlamlara göre düzelt */
                int32_t u = (dot > 2047 ? 2047 : dot < -2047 ? -2047 : dot) + 2048;
                j1 = u >> 7; w1 = u & 127;
                c1 = node * 256 + (int)(h & 255);
                if (oz_ap1) c1 = (c1 * 4 + hk4) * 4 + gcq;
                c2 = node * 64 + (af ? (mxf > 49152 ? 2 : 1) : 0) * 16 + (okf ? 1 + (flen >= 32) : 0) * 4 + (ar ? 1 : 0) * 2 + okr;
                if (oz_aph) c2 = c2 * 4 + hl4;
                if (oz_ap2g) c2 = c2 * 4 + gcq;
                int64_t a1 = ((int64_t)APM1[c1][j1] * (128 - w1) + (int64_t)APM1[c1][j1 + 1] * w1) >> 7;
                int64_t a2 = ((int64_t)APM2[c2][j1] * (128 - w1) + (int64_t)APM2[c2][j1 + 1] * w1) >> 7;
                if (oz_ap3) {
                    c3 = (node << (2 * AP3K)) + (int)(h & (((uint64_t)1 << (2 * AP3K)) - 1));
                    int64_t a3 = ((int64_t)APM3[c3][j1] * (128 - w1) + (int64_t)APM3[c3][j1 + 1] * w1) >> 7;
                    pr = (int32_t)(((((int64_t)pm << 8) + 2 * a1 + 2 * a2 + 2 * a3) / 7 + 128) >> 8);
                } else
                    pr = (int32_t)(((((int64_t)pm << 8) + 2 * a1 + 2 * a2) / 5 + 128) >> 8);
            }
            int p16 = pr < 16 ? 16 : pr > 65520 ? 65520 : pr;
            int y;
            if (mode == 0) { y = pbit[sym][d]; enc(y, p16); } else y = dec(p16);
            if (USE_SSE && child[node][y] >= 0) {           /* sonraki düğümün SSE satırları: bağlamları şimdi belli, şimdiden istenir */
                const int nd = child[node][y];
                int c1n = nd * 256 + (int)(h & 255); if (oz_ap1) c1n = (c1n * 4 + hk4) * 4 + gcq;
                onal_apm(APM1[c1n]);
                if (oz_ap3) onal_apm(APM3[(nd << (2 * AP3K)) + (int)(h & (((uint64_t)1 << (2 * AP3K)) - 1))]);
            }
            int32_t yq = y << 16;
            if (oz_hat) { int32_t ae = yq - p16; if (ae < 0) ae = -ae; ehat += asr32(ae - ehat, HAR); ehk += asr32(ae - ehk, HAR2); }
            if (USE_SSE) {
                const int64_t RA = 1311, Y = (int64_t)y << 24;   /* 0,02, Q16 */
                APM1[c1][j1] += (int32_t)rsh64((Y - APM1[c1][j1]) * (128 - w1) * RA, 23);
                APM1[c1][j1 + 1] += (int32_t)rsh64((Y - APM1[c1][j1 + 1]) * w1 * RA, 23);
                APM2[c2][j1] += (int32_t)rsh64((Y - APM2[c2][j1]) * (128 - w1) * RA, 23);
                APM2[c2][j1 + 1] += (int32_t)rsh64((Y - APM2[c2][j1 + 1]) * w1 * RA, 23);
                if (oz_ap3) {
                    APM3[c3][j1] += (int32_t)rsh64((Y - APM3[c3][j1]) * (128 - w1) * RA, 23);
                    APM3[c3][j1 + 1] += (int32_t)rsh64((Y - APM3[c3][j1 + 1]) * w1 * RA, 23);
                }

            }
            if (NN) {
                int32_t e = yq - pm;                                            /* Q16 */
                for (int j = 0; j < NH; j++) {
                    int64_t g = rsh64(rsh64((int64_t)e * VH[j], 12) * hi2[j], 24);
                    g = rsh64(g * NLR, 24);
                    VH[j] = sat32(VH[j] + rsh64((int64_t)e * hh[j] * NLR, 28), WLIM);
                    uint64_t ag = (uint64_t)(g < 0 ? -g : g);
                    if (ag * (uint64_t)xmax < 32768) continue;      /* budama: bu satırın her güncellemesi kesin 0 */
                    int32_t *w = WH[j];
                    if (ag <= ((uint64_t)1 << 29)) {               /* 32 bit yol: g = gh*2^16 + gl, gl 0..65535 (aynı sonuç) */
                        int32_t gh = (int32_t)asr64(g, 16), gl = (int32_t)(g - (int64_t)gh * 65536);
                        for (int t = 0; t < NNI; t++) {
                            int32_t v = w[t] + gh * xn[t] + asr32(gl * xn[t] + 32768, 16);
                            w[t] = v > WLIM ? WLIM : v < -WLIM ? -WLIM : v;
                        }
                    } else
                        for (int t = 0; t < NNI; t++) w[t] = sat32(w[t] + rsh64(g * xn[t], 16), WLIM);
                }
                VH[NHM] = sat32(VH[NHM] + rsh64((int64_t)e * NLR, 16), WLIM);
            }
            train_g(W[ws], in, gir, yq - pk[0], LR);
            if (MX > 1) {
                train_g(W1[wk[1]], in, gir, yq - pk[1], LR);
                if (MX > 2) train_g(W2m[wk[2]], in, gir, yq - pk[2], LR);
                train(WF[wfi], in2, MX + 1, yq - pm, LR2);
            }
            if (oz_yerel) {
                const int32_t hedef = y ? 65535 : 0;
                for (int k = 0; k < NYE; k++) if (YR[k]) *yp[k] = (uint16_t)(*yp[k] + asr32(hedef - *yp[k], YR[k]));
            }
            for (int m = 0; m < NM; m++) upd(bk[m], node, y);
            if (oz_xcm) { const int32_t hd = y ? 65535 : 0; xp1[node] = (uint16_t)(xp1[node] + asr32(hd - xp1[node], 5));
                          xp2[node] = (uint16_t)(xp2[node] + asr32(hd - xp2[node], 5)); }
            if (okf) { updm(&MPF[lbf][node], y == ebf); if (y != ebf) okf = 0; }
            if (okr) { updm(&MPR[lbr][node], y == ebr); if (y != ebr) okr = 0; }
            int c = child[node][y];
            d++;
            if (c < 0) { sym = -c - 1; break; }
            node = c;
        }
        ZBIT(5);
        if (oz_kod) {
            const uint64_t km = ((uint64_t)1 << (2 * KDO[KDP])) - 1;
            for (int q = 0; q < KDS; q++) {                /* her hipotezin bu bazdaki maliyeti (bit, Q16) */
                const uint16_t *t = KDT[KDP][((uint64_t)kd_sinif(q, i3) << (2 * KDO[KDP])) + (h & km)];
                int32_t mal = 0;
                for (int dd = 0; dd < plen[sym]; dd++) mal += KDL[(pbit[sym][dd] ? t[pnode[sym][dd]] : 65536 - t[pnode[sym][dd]]) >> 4];
                KDPU[q] += asr32(mal - KDPU[q], KDU);
            }
            for (int k = 0; k < NKD; k++) for (int dd = 0; dd < plen[sym]; dd++) kd_gun(&kdp[k][pnode[sym][dd]], pbit[sym][dd]);
        }
        if (mode) DZ_KOY(seq, i, sym);
        h = (h << 2) | (uint64_t)sym;
        rc = (rc >> 2) | ((uint64_t)(3 - sym) << 62);
        if (oz_gc) gcw += asr32(((sym == 1 || sym == 2) ? 65535 : 0) - gcw, GCR);
        /* önceden getir: sonraki bazın kovaları, ters-tümleyen kovaları, k-mer dizinleri, eşleşme tablosu.
         * Veri, aşağıdaki küme işi sürerken gelir. Ters-tümleyen güncellemesi kümelerden sonraya alındı
         * (kümeler kovalara dokunmaz: sonuç aynı). Kısa dizide (yay; YAY_N) kova istekleri tek seferde değil, aşağıdaki
         * işlerin arasına yayılarak verilir: ters-tümleyen kovalar iki küme güncellemesinin arasında, sonraki bazın kovaları
         * ikisinden sonra. */
        for (int m = 0; m < NM; m++) {
            int k = ORD[m];
            kh[m] = kova_karma(m, h & (((uint64_t)1 << (2 * k)) - 1)); if (!yay) ONAL(kova_adres(m, kh[m]));
            if (ir && i >= (uint64_t)k) { irh[m] = kova_karma(m, rc >> (64 - 2 * k)); if (!yay) ONAL(kova_adres(m, irh[m])); }
        }
        uint32_t *a11f = NULL, *a11r = NULL, *a20f = NULL, *a20r = NULL;   /* bu bazın tohum dizini satırları (ileri ve ters-tümleyen anahtar) */
        if (rm) {
            if (i + 1 >= (uint64_t)(SPW ? SPW : RK)) {
                uint64_t km = SPW ? sp_topla(h) : h & (((uint64_t)1 << (2 * RK)) - 1), rkm = SPW ? sp_topla(rc >> (64 - 2 * SPW)) : rc >> (64 - 2 * RK);
                int dir1 = 2 * RK <= R1B;
                a11f = R11 + (dir1 ? km : hsh(km, 55) >> (64 - R1B)) * S11; ONAL(a11f);
                a11r = R11 + (dir1 ? rkm : hsh(rkm, 55) >> (64 - R1B)) * S11; ONAL(a11r);
            }
            if (K2 && i + 1 >= (uint64_t)K2) {
                a20f = R20 + (hsh(h & (((uint64_t)1 << (2 * K2)) - 1), 77) >> (64 - K2B)) * S20; ONAL(a20f);
                a20r = R20 + (hsh(rc >> (64 - 2 * K2), 77) >> (64 - K2B)) * S20; ONAL(a20r);
            }
        }
        const int mt_var = i + 1 >= ML;
        const uint64_t amf = mt_var ? hsh(h & mML, 99) >> (64 - MTB) : 0, amr = mt_var ? hsh(rc >> (64 - 2 * ML), 99) >> (64 - MTB) : 0;
        if (mt_var) { ONAL(MT + amf); ONAL(MT + amr); }
        ZBIT(6);
        /* tekrar kümeleri: güncelle. Yeni adaylar ve dizine yazma en sonda (eşleşme modellerinden sonra): aradaki işler kümelere ve
         * dizinlere dokunmaz, sonuç aynı. Burada yalnız adayların dizideki yerleri önceden istenir. */
        const uint32_t son8 = rm && i >= 7 ? pak8((int64_t)i - 7) : 0, tson8 = (uint32_t)(~h & 0xFFFF);
        if (rm) set_upd(&KF, 1, seq, sym, (int64_t)i, son8, tson8);
        if (yay && ir) for (int m = 0; m < NM; m++) if (i >= (uint64_t)ORD[m]) ONAL(kova_adres(m, irh[m]));
        if (rm) set_upd(&KR, 0, seq, sym, (int64_t)i, son8, tson8);
        if (yay) for (int m = 0; m < NM; m++) ONAL(kova_adres(m, kh[m]));
        if (rm) {
            ZBAS();
            if (onal_dizi) {
                const int64_t W = SPW ? SPW : RK;
                if (a20r) for (int st = 0; st < S20; st++) {
                    const int64_t c = a20r[st]; if (!c) break;
                    const uint64_t w = (uint64_t)(c < K2 ? 0 : c - K2) >> 5; ONALO(seq + w); ONALO(seq + w + 1);
                }
                if (a20f) for (int st = 0; st < S20; st++) {
                    const int64_t c = a20f[st]; if (!c) break;
                    const uint64_t w = (uint64_t)(c < 32 ? 0 : c - 32) >> 5; ONALO(seq + w); ONALO(seq + w + 1);
                }
                if (a11r) for (int st = 0; st < S11; st++) {
                    const int64_t c = a11r[st]; if (!c) break;
                    const uint64_t w = (uint64_t)(c < W ? 0 : c - W) >> 5; ONALO(seq + w); ONALO(seq + w + 1);
                }
                if (a11f) for (int st = 0; st < S11; st++) {
                    const int64_t c = a11f[st]; if (!c) break;
                    const uint64_t w = (uint64_t)(c < 32 ? 0 : c - 32) >> 5; ONALO(seq + w); ONALO(seq + w + 1);
                }
                if (mt_var) {                      /* eşleşme modeli yeni eşleşme arayacaksa onun adayı da */
                    if (!(flen && sym == psf)) { const int64_t c = MT[amf]; if (c >= ML) { const uint64_t w = (uint64_t)(c - ML) >> 5; ONALO(seq + w); ONALO(seq + w + 1); } }
                    if (!(rlen && sym == psr)) { const int64_t c = MT[amr]; if (c >= ML) { const uint64_t w = (uint64_t)(c - ML) >> 5; ONALO(seq + w); ONALO(seq + w + 1); } }
                }
            }
            ZBIT(7);
        }
        if (oz_kod) {                              /* kodon modeli: karşı zincirin sınıfına ters-tamamlayıcı güncelleme */
            for (int k = 0; k < NKD; k++) {
                const int kk = KDO[k];
                if (i < (uint64_t)kk) continue;
                /* i-kk konumundaki bazın sınıfı aynı üçlüde (konum - kk) mod 3; karşı zincirde kodon konumu 2 - o */
                const int cm = kds == 6 ? 6 : (1 - kds / 3) * 3 + (2 - ((kds % 3 - kk) % 3 + 3) % 3);
                const int s2 = 3 - (int)((h >> (2 * kk)) & 3);
                uint16_t *t = KDT[k][((uint64_t)cm << (2 * kk)) + (rc >> (64 - 2 * kk))];
                for (int dd = 0; dd < plen[s2]; dd++) kd_gun(&t[pnode[s2][dd]], pbit[s2][dd]);
            }
            i3 = i3 == 2 ? 0 : i3 + 1;
        }
        if (ir) {                                  /* ters-tamamlayıcı yönde de öğren */
            for (int m = 0; m < NM; m++) {
                int k = ORD[m];
                if (i < (uint64_t)k) continue;
                int s2 = 3 - (int)((h >> (2 * k)) & 3);
                Bucket *b = kova_al(m, irh[m]);
                for (int dd = 0; dd < plen[s2]; dd++) upd(b, pnode[s2][dd], pbit[s2][dd]);
            }
        }
        ZBAS();
        /* eşleşme modelleri */
        if (flen) { if (sym == psf) { flen++; fptr++; } else flen = 0; }
        if (rlen) { if (sym == psr) { rlen++; rptr--; if (rptr < 0) rlen = 0; } else rlen = 0; }
        if (flen > 65000) flen = 65000;
        if (rlen > 65000) rlen = 65000;
        if (mt_var) {
            const uint64_t kf = amf;
            if (!rlen) {
                const uint64_t kr = amr;
                int64_t cand = MT[kr];
                if (cand >= ML + 1) {
                    int ok = 1;
                    for (int t = 0; t < ML && ok; t++) ok = DZ(seq, cand - ML + t) == 3 - DZ(seq, i - t);
                    if (ok) { rptr = cand - ML - 1; rlen = ML; }
                }
            }
            if (!flen) {
                int64_t cand = MT[kf];
                if (cand > 0) {
                    int ok = 1;
                    for (int t = 0; t < ML && ok; t++) ok = DZ(seq, cand - ML + t) == DZ(seq, i + 1 - ML + t);
                    if (ok) { fptr = cand; flen = ML; }
                }
            }
            MT[kf] = (uint32_t)(i + 1);
        }
        ZBIT(8);
        if (rm) {                                  /* yeni adaylar, k-mer dizinlerine yazma */
            ZBAS();
            dg_hazirla((int64_t)i);
            /* aday: paketli k-mer karşılaştırması (karma dizinde; tek sözcük), sonra 32 bazlık doğrulama, en son "zaten kümede mi"
             * (L1, dallanmasız). Sınamalar yan etkisiz; sıraları sonucu değiştirmez. */
            if (a20f) {                            /* ikinci ölçek: k=20 tohumlar (doğrulanmış) */
                uint64_t m2 = ((uint64_t)1 << (2 * K2)) - 1;
                uint64_t ileri = (rc >> (64 - 2 * K2)) ^ m2, ters = ~h & m2;   /* son K2 baz ileri sırada / tümleyen ters sırada */
                uint32_t *sl = a20r;
                for (int st = 0; st < S20 && (REPL || NR < RMAX); st++) {
                    uint32_t c = sl[st]; if (!c) break;
                    int64_t e = (int64_t)c - 1, pos = e - K2;
                    if (pos >= 0 && pakk(e - K2 + 1, K2) == ters) {
                        const int dm = dg_ters(e - K2 + 1, (int64_t)i);
                        if (!dg_red(dm) && !has_pos(&KR, pos)) ekle(&KR, pos, 0, seq, dm, K2);
                    }
                }
                sl = a20f;
                for (int st = 0; st < S20 && (REPL || NF < RMAX); st++) {
                    uint32_t c = sl[st]; if (!c) break;
                    int64_t e = (int64_t)c - 1, pos = e + 1;
                    if (pakk(e - K2 + 1, K2) == ileri) {
                        const int dm = dg_ileri(e);
                        if (!dg_red(dm) && !has_pos(&KF, pos)) ekle(&KF, pos, 1, seq, dm, K2);
                    }
                }
                if (K2S <= 1 || i % (uint64_t)K2S == 0) { memmove(sl + 1, sl, (S20 - 1) * sizeof *sl); sl[0] = (uint32_t)(i + 1); }
            }
            if (a11f) {                            /* kısa tohum: son RK baz, ya da son SPW bazdan maskeyle seçilen RK baz */
                const int W = SPW ? SPW : RK;
                int dir1 = 2 * RK <= R1B;
                const uint64_t mW = W >= 32 ? ~(uint64_t)0 : ((uint64_t)1 << (2 * W)) - 1, vm = SPW ? SPMR : mW;   /* karma dizinde doğrulama: maskeli */
                uint64_t ileri = (rc >> (64 - 2 * W)) ^ mW, ters = ~h & mW;       /* son W baz ileri sırada / tümleyen ters sırada */
                uint32_t *sl = a11r;
                for (int st = 0; st < S11 && (REPL || NR < RMAX); st++) {    /* ters: önceki kopyanın başından geriye */
                    uint32_t c = sl[st]; if (!c) break;
                    int64_t e = (int64_t)c - 1, pos = e - W;
                    if (pos < 0) continue;
                    if (dir1 || ((pakk(e - W + 1, W) ^ ters) & vm) == 0) {
                        const int dm = dg_ters(e - W + 1, (int64_t)i);
                        if (!dg_red(dm) && !has_pos(&KR, pos)) ekle(&KR, pos, 0, seq, dm, RK);
                    }
                }
                sl = a11f;
                for (int st = 0; st < S11 && (REPL || NF < RMAX); st++) {    /* ileri: önceki kopyanın devamı */
                    uint32_t c = sl[st]; if (!c) break;
                    int64_t e = (int64_t)c - 1, pos = e + 1;
                    if (dir1 || ((pakk(e - W + 1, W) ^ ileri) & vm) == 0) {
                        const int dm = dg_ileri(e);
                        if (!dg_red(dm) && !has_pos(&KF, pos)) ekle(&KF, pos, 1, seq, dm, RK);
                    }
                }
                memmove(sl + 1, sl, (S11 - 1) * sizeof *sl); sl[0] = (uint32_t)(i + 1);
            }
            ZBIT(7);
        }
        if (USE_SSE) {                             /* sonraki bazın ilk düğümünün SSE satırları (sınıfları bu bazın sonunda belli) */
            const int hk4n = ehk < HAE2[0] ? 0 : ehk < HAE2[1] ? 1 : ehk < HAE2[2] ? 2 : 3, gcqn = gcw < GCE[0] ? 0 : gcw < GCE[1] ? 1 : gcw < GCE[2] ? 2 : 3;
            int c1n = (int)(h & 255); if (oz_ap1) c1n = (c1n * 4 + hk4n) * 4 + gcqn;
            onal_apm(APM1[c1n]);
            if (oz_ap3) onal_apm(APM3[(int)(h & (((uint64_t)1 << (2 * AP3K)) - 1))]);
        }
    }
#ifdef ZAMAN
    { double t = 0; for (int k = 0; k < 9; k++) t += (double)ZS[k];
      static const char *ad[9] = {"set update", "set normalize", "set compact+indel", "set distribution", "bucket lookup",
                                  "bit loop (mixers, network, SSE)", "reverse-complement update", "candidates + k-mer index", "match model"};
      fprintf(stderr, "TIME total %.0f cycles/base\n", t / (double)(n ? n : 1));
      for (int k = 0; k < 9; k++) fprintf(stderr, "  %-36s %5.1f%%  %6.0f cycles/base\n", ad[k], 100.0 * ZS[k] / t, (double)ZS[k] / (double)(n ? n : 1)); }
#endif
    if (!SESSIZ && isatty(2)) fprintf(stderr, "\n");
    W2 = NULL;
}

/* ==================== hızlı çekirdek (seviye 1 ve 2; dosyada bayrak b4, biçim 4) ====================
 * Ana modelden ayrı, yalın bir model; onunla tablo paylaşmaz. Çekirdek tamsayıdır.
 *   - En çok HKM bağlam modeli. Yuva 8 bayt: 3 düğüm x (12 bit olasılık << 4 | 4 bit sayaç) + 16 bit denetim.
 *     Derece <= 12 ise tablo doğrudan (4^k yuva); değilse karma: grup = son baz hariç bağlamın karması, yuva = son baz
 *     (bir sonraki bazın dört olası yuvası aynı önbellek satırındadır, bir adım önceden getirilir).
 *   - Karıştırıcı: stretch (ST16) -> ağırlıklar (Q16) -> squash (SQT). Tek modelde de ham olasılığı ayarlar.
 *   - Tekrar işaretçileri (HK_NP > 0): k-mer dizini her tohumun son konumunu tutar. Aday, son 32 bazın bit maskesiyle
 *     doğrulanır (en az HK_VT eşleşme). İşaretçinin 32 bitlik isabet geçmişi, isabet olasılığını uyarlanır tablodan
 *     (HS0: ilk bit, HS1: ikinci bit) seçer; ileri ve ters-tümleyen yön; son HK_DW adımda isabet HK_DT'nin altına
 *     düşen işaretçi bırakılır. İşaretçiler puana (geçmişteki isabet sayısı) göre sıralı tutulur.
 *   - Düzeltme tablosu (HK_XCM): bağlam = en iyi işaretçinin tahmin ettiği baz x düzeyi x son 2 baz.
 *   - Ağırlık kümesi: etkin işaretçi sayısı (1..3) x en iyi işaretçinin düzeyi (0..7), ikinci düğümde ayrıca ilk bitin
 *     en iyi işaretçiyle tutup tutmadığı; etkin işaretçi yokken en yüksek dereceli modelin o düğümdeki sayacı
 *     (işaretçili ayarda 0..7, işaretçisiz ayarda 0..15).
 * Baz ikilisi (ilk bit, ikinci bit): HK_AGAC 0: {A,T}|{C,G}; 1: {A,C}|{G,T}; 2: {A,G}|{C,T}. */
#define HKM 4                 /* en çok bağlam modeli */
#define HKP 16                /* en çok işaretçi (kimlik 0-4: 8) */
#define HKSL 16               /* güçlü çekirdek: dizin kovasında en çok yuva */
#define HKG 32                /* karıştırıcı girdisi: en çok HKM + HKP + 2 + NKD + 5 = 30 (modeller, düzeltme tablosu, kodon, yerel, sabit,
                                 işaretçiler); 8'in katı: güçlü çekirdek girdileri sekizlik öbeklerle toplar */
#define HKS2 96               /* ikinci karıştırıcının ağırlık kümesi: 3 düğüm x 4 son baz x 4 hata sınıfı x işaretçi var/yok */
#define HKE_MX2 1             /* HK_EK bitleri (güçlü çekirdek; açıklama: hk_calis_g) */
#define HKE_SSE 2
#define HKE_IND 4
#define HKE_KOD 8
#define HKE_YER 16
#define HKE_TUM 31
#define HKS 160               /* ağırlık kümesi: 32 (1. düğüm) + 2 x 64 (2. düğüm) */
#define HKB (1 << 16)         /* G/Ç tamponu */
#define HKW_LIM (1 << 24)     /* |ağırlık| <= 256 (Q16) */
typedef struct { uint16_t p[3]; uint16_t chk; } Yuva;
typedef struct { int64_t pos; uint32_t gec, kosu; int yon, puan; } Isr;   /* konum, isabet geçmişi, kesintisiz isabet, yön, puan */
static int HIZLI = 0;
static int HK_NCM = 2, HK_ORD[HKM] = {1, 11, 0, 0}, HK_HB = 24, HK_NP = 0, HK_RK = 12, HK_IB = 24, HK_VT = 22, HK_DW = 16, HK_DT = 9,
           HK_RC = 1, HK_XCM = 0, HK_AGAC = 2, HK_LIM = 15, HK_CL = 24, HK_MSH = 15, HK_SMR = 6;   /* hk_hazir() seviyeye göre verir */
static int HK_TB[HKM], HK_DOG[HKM];
static int HK_GUCLU = 0, HK_S = 1, HK_EK = 0, HK_SSEB = 6;   /* güçlü çekirdek (kimlik 5, 6): kova başına yuva, ek bayraklar, SSE bağlamının baz sayısı */
static int32_t HKW2[HKS2][HKG];
static uint16_t *HAPM, *HAPM2;
static uint16_t HYL0a[3], HYL0b[3], HYL1[4][3], HYL2[16][3], HYL3[64][3];
static Yuva *HT[HKM];
static uint32_t *HIDX;
static uint64_t *HW2;
static int32_t HKW[HKS][HKG];
static uint16_t HS0[2048], HS1[2048], HXT[5 * 8 * 16][3];
static Isr HP[HKP]; static int HNA;

static inline int pop32(uint32_t v) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcount(v);
#else
    v = v - ((v >> 1) & 0x55555555u); v = (v & 0x33333333u) + ((v >> 2) & 0x33333333u);
    return (int)((((v + (v >> 4)) & 0x0F0F0F0Fu) * 0x01010101u) >> 24);
#endif
}
static inline uint32_t esit32(uint64_t a, uint64_t b) {        /* 2 bitlik grupların eşitliği -> 32 bit (grup j -> bit j) */
    uint64_t x = a ^ b; x = ~(x | (x >> 1)) & 0x5555555555555555ULL;
    x = (x | (x >> 1)) & 0x3333333333333333ULL;
    x = (x | (x >> 2)) & 0x0F0F0F0F0F0F0F0FULL;
    x = (x | (x >> 4)) & 0x00FF00FF00FF00FFULL;
    x = (x | (x >> 8)) & 0x0000FFFF0000FFFFULL;
    x = (x | (x >> 16)) & 0x00000000FFFFFFFFULL;
    return (uint32_t)x;
}
static inline uint32_t cevir32(uint32_t v) {                    /* bit sırasını çevir */
    v = ((v >> 1) & 0x55555555u) | ((v & 0x55555555u) << 1);
    v = ((v >> 2) & 0x33333333u) | ((v & 0x33333333u) << 2);
    v = ((v >> 4) & 0x0F0F0F0Fu) | ((v & 0x0F0F0F0Fu) << 4);
    v = ((v >> 8) & 0x00FF00FFu) | ((v & 0x00FF00FFu) << 8);
    return (v >> 16) | (v << 16);
}
static inline uint64_t cevir_grup(uint64_t v) {                 /* 2 bitlik grupların sırasını çevir */
    v = ((v >> 2) & 0x3333333333333333ULL) | ((v & 0x3333333333333333ULL) << 2);
    v = ((v >> 4) & 0x0F0F0F0F0F0F0F0FULL) | ((v & 0x0F0F0F0F0F0F0F0FULL) << 4);
    v = ((v >> 8) & 0x00FF00FF00FF00FFULL) | ((v & 0x00FF00FF00FF00FFULL) << 8);
    v = ((v >> 16) & 0x0000FFFF0000FFFFULL) | ((v & 0x0000FFFF0000FFFFULL) << 16);
    return (v >> 32) | (v << 32);
}
static inline uint64_t hk_pakk(int64_t s) {                     /* s..s+31 bazları, s en düşük bitlerde */
    uint64_t w = (uint64_t)s >> 5; unsigned sh = (unsigned)(s & 31) * 2;
    return (HW2[w] >> sh) | ((HW2[w + 1] << 1) << (63 - sh));
}
/* HW2 dizinin kendisidir (2 bit/baz; ayrı kopya tutulmaz). Pencere henüz kodlanmamış bazlara taşabiliyorsa bu kullanılır: i'den
 * sonraki bazlar 0 sayılır. Açarken dizinin o kısmı zaten 0'dır; sıkıştırırken dizi baştan dolu olduğu için maskelenir. */
static inline uint64_t hk_pakk_o(int64_t s, int64_t i) {
    const uint64_t v = hk_pakk(s); const int64_t k = i - s + 1;        /* pencerede bilinen baz sayısı */
    return k >= 32 ? v : k <= 0 ? 0 : v & (((uint64_t)1 << (2 * k)) - 1);
}
static inline void yuva_sifirla(Yuva *s) { s->p[0] = s->p[1] = s->p[2] = 32768; }
static inline void yuva_gun(Yuva *s, int nd, int y) {           /* sayaç: hız 1/(n+1,6), n <= HK_LIM */
    int v = s->p[nd], n = v & 15, p = v >> 4;
    if (y) p += ((4095 - p) * (int)RT[n]) >> 16; else p -= (p * (int)RT[n] + 65535) >> 16;
    if (p < HK_CL) p = HK_CL;
    if (p > 4095 - HK_CL) p = 4095 - HK_CL;
    if (n < HK_LIM) n++;
    s->p[nd] = (uint16_t)(p << 4 | n);
}
static inline void hk_oran(uint16_t *t, int ok, int s) { int v = *t; v += ok ? (65535 - v) >> s : -(v >> s); *t = (uint16_t)v; }
static inline int hk_duzey(uint32_t gec, uint32_t kosu) {       /* işaretçinin düzeyi 0..7 */
    if (kosu >= 24) return kosu >= 256 ? 7 : kosu >= 128 ? 6 : kosu >= 64 ? 5 : kosu >= 32 ? 4 : 3;
    const int pc = pop32((gec >> 8) & 0xFFFF);
    return pc >= 16 ? 3 : pc >= 13 ? 2 : pc >= 9 ? 1 : 0;
}
static inline void hk_isr_kur(int64_t pos, int yon, uint32_t gec) {
    for (int r = 0; r < HNA; r++) if (HP[r].pos == pos && HP[r].yon == yon) return;
    const int puan = pop32(gec); int r;
    if (HNA < HK_NP) r = HNA++;
    else { r = HNA - 1; if (HP[r].puan >= puan) return; }
    HP[r].pos = pos; HP[r].yon = yon; HP[r].gec = gec; HP[r].puan = puan;
    { uint32_t t = ~gec, k = 0; while (k < 32 && !(t & 1)) { t >>= 1; k++; } HP[r].kosu = k; }
    for (; r > 0 && HP[r].puan > HP[r - 1].puan; r--) { Isr t = HP[r]; HP[r] = HP[r - 1]; HP[r - 1] = t; }
}

#define HK3_KOD_N ((uint64_t)1 << 24)              /* bundan kısa dizide kodon modeli hep açık; uzunda yalnız kodon dönemselliği baskınsa */
#ifndef HK3_NP
#define HK3_NP 8
#endif
#ifndef HK3_S
#define HK3_S 4
#endif
#ifndef HK3_EK
#define HK3_EK (HKE_MX2 | HKE_SSE | HKE_IND)
#endif
/* seviye varsayılanları; tablo boyları dizi boyuna bağlı (biçim 4'ün kuralı: kimlik 1, 2, 3, 5 dosyaları bu kurala göre açılır) */
static void hk_hazir(int kimlik, uint64_t n) {
    int lg = 0; while (lg < 40 && ((uint64_t)1 << lg) < n) lg++;
    int ust = (lg + 1) / 2 + 1; if (ust < 6) ust = 6; if (ust > 11) ust = 11;
    HK_RK = 12; HK_VT = 22; HK_DW = 16; HK_DT = 9; HK_RC = 1; HK_AGAC = 2; HK_LIM = 15; HK_CL = 24; HK_SMR = 6;
    HK_GUCLU = kimlik == 3; HK_S = 1; HK_EK = 0; HK_SSEB = 6;
    HK_IB = lg + 1 < 16 ? 16 : lg + 1 > 24 ? 24 : lg + 1;        /* dizin: dizi boyunun ~2 katı, en çok 4^12 (doğrudan) */
    HK_HB = HK_IB;                                                /* karma tablo biti (varsayılan dereceler doğrudan: kullanılmaz) */
    /* dereceler (0.14.2'de ölçülerek seçildi; T2T'de -1 -%0,24, -2 -%0,37, E. coli'de -%1,5 ve -%1,1; süre +%1-8, bellek aynı):
     * seviye 1: 1, ara, üst (dizi boyunda 1, 6, 11); seviye 2: 1, iki ara, üst (1, 4, 8, 11) + 6 işaretçi + düzeltme tablosu */
    HK_ORD[0] = 1; HK_ORD[3] = 0;
    if (kimlik == 1) {                                            /* seviye 1: yalnız bağlam modelleri */
        HK_NCM = 3; HK_ORD[1] = (1 + ust) / 2; HK_ORD[2] = ust;
        HK_NP = 0; HK_XCM = 0; HK_MSH = 15;
    } else {                                                      /* seviye 2: + 6 işaretçi + düzeltme tablosu */
        HK_NCM = 4; HK_ORD[1] = 1 + (ust - 1) * 3 / 10; HK_ORD[2] = 1 + (ust - 1) * 7 / 10; HK_ORD[3] = ust;
        HK_NP = 6; HK_VT = 24; HK_XCM = 1; HK_MSH = 16;
        if (kimlik == 3) {                                        /* seviye 3: güçlü çekirdek (kodon modeli ve desen kodlayıcının seçimi) */
            HK_NP = HK3_NP; HK_S = HK3_S; HK_EK = HK3_EK;
            HK_IB = lg - 1 < 16 ? 16 : lg - 1 > 24 ? 24 : lg - 1;   /* kovada 4 yuva: dizin dizi boyunun ~yarısı kadar kova (bellek seviye 2 kadar) */
            HK_HB = HK_IB;
        }
    }
}
/* Hızlı çekirdekte aralıklı tohum (biçim 4, kimlik 3 ve 4): ana modeldeki gibi (bkz. SPW, SPM): dizinin anahtarı son HSPW bazlık
 * pencereden maskeyle seçilen HK_RK baz. Dizin tek yuvalı olduğundan kazanç ana modeldekinden büyük (ölçüm, -2, 0.16'ya göre:
 * insan/fare/kivi 5-8 M bazda -%0,33…-%0,85, chr21 -%0,71, 139 M baz insan -%0,73; bakteride kodon deseniyle -%0,20…-%0,34). */
static int HSPW = 0; static uint32_t HSPM = 0;
static int HSPN = 0; static uint8_t HSPS[16], HSPL[16], HSPO[16];
static inline uint64_t hsp_topla(uint64_t x) {
    uint64_t r = 0;
    for (int k = 0; k < HSPN; k++) r |= ((x >> HSPS[k]) & (((uint64_t)1 << HSPL[k]) - 1)) << HSPO[k];
    return r;
}
static int hsp_gecerli(void) {
    if (!HSPW) return HSPM == 0;
    if (!HK_NP || HK_RK > 31 || HSPW < 8 || HSPW > 32 || !(HSPM & 1) || !(HSPM >> (HSPW - 1) & 1) || (HSPW < 32 && HSPM >> HSPW)) return 0;
    int c = 0; for (int d = 0; d < HSPW; d++) c += (int)(HSPM >> d & 1);
    return c == HK_RK;
}
static void hsp_kur(void) {                      /* HSPW, HSPM geçerli olmalı */
    int ag = 0;
    HSPN = 0;
    for (int d = 0; d < HSPW; ) {
        if (!(HSPM >> d & 1)) { d++; continue; }
        const int b = d; while (d < HSPW && (HSPM >> d & 1)) d++;
        HSPS[HSPN] = (uint8_t)(2 * b); HSPL[HSPN] = (uint8_t)(2 * (d - b)); HSPO[HSPN] = (uint8_t)(2 * ag); HSPN++; ag += d - b;
    }
}
static int hk_gecerli(uint64_t n) {              /* hem sıkıştırırken hem açarken aynı denetim (bellek ayırmadan önce) */
    int lg = 0; while (lg < 40 && ((uint64_t)1 << lg) < n) lg++;
    const int tavan = lg + 3 < 16 ? 16 : lg + 3 > 30 ? 30 : lg + 3;   /* karma tablo ve dizin, dizi boyunun 8 katından büyük olamaz */
    if (HK_NCM < 1 || HK_NCM > HKM) return 0;
    for (int m = 0; m < HK_NCM; m++) if (HK_ORD[m] < 1 || HK_ORD[m] > 32) return 0;
    if (HK_GUCLU ? (HK_NP < 1 || HK_S < 1 || HK_S > HKSL || (HK_EK & ~HKE_TUM) || HK_SSEB < 2 || HK_SSEB > 8) : (HK_NP > 8 || HK_S != 1 || HK_EK)) return 0;
    if (HK_HB < 12 || HK_HB > tavan || HK_NP < 0 || HK_NP > HKP || HK_RK < 8 || HK_RK > 32 || HK_IB < 12 || HK_IB > tavan) return 0;
    if (2 * HK_RK < HK_IB) return 0;
    return HK_VT >= 1 && HK_VT <= 32 && HK_DW >= 1 && HK_DW <= 32 && HK_DT >= 0 && HK_DT <= HK_DW && HK_RC >= 0 && HK_RC <= 1 &&
           HK_XCM >= 0 && HK_XCM <= 1 && HK_AGAC >= 0 && HK_AGAC <= 2 && HK_LIM >= 1 && HK_LIM <= 15 && HK_CL >= 0 && HK_CL <= 2047 &&
           HK_MSH >= 8 && HK_MSH <= 24 && HK_SMR >= 1 && HK_SMR <= 12 && hsp_gecerli();
}
static int hk_ortam(void) {                      /* DNACM_H* değişkenleri; biri bile verilmişse 1 (ayarlar başlığa açık yazılır) */
    static const char *ad[14] = {"DNACM_HHB", "DNACM_HNP", "DNACM_HRK", "DNACM_HIB", "DNACM_HVT", "DNACM_HDW", "DNACM_HDT", "DNACM_HRC",
                                 "DNACM_HXCM", "DNACM_HAGAC", "DNACM_HLIM", "DNACM_HCL", "DNACM_HMSH", "DNACM_HSMR"};
    int *v[14] = {&HK_HB, &HK_NP, &HK_RK, &HK_IB, &HK_VT, &HK_DW, &HK_DT, &HK_RC, &HK_XCM, &HK_AGAC, &HK_LIM, &HK_CL, &HK_MSH, &HK_SMR};
    int var = 0;
    const char *s = getenv("DNACM_HCM");         /* bağlam dereceleri: "2,11" */
    if (s) {
        var = 1; HK_NCM = 0;
        for (int k = 0; k <= HKM && *s; k++) {
            char *e; long x = strtol(s, &e, 10); if (e == s) break;
            if (k == HKM) { HK_NCM = HKM + 1; break; }
            HK_ORD[HK_NCM++] = (int)x; s = *e == ',' ? e + 1 : e;
        }
    }
    const int rk0 = HK_RK, ib0 = HK_IB;
    for (int k = 0; k < 14; k++) if (getenv(ad[k])) { *v[k] = atoi(getenv(ad[k])); var = 1; }
    if (getenv("DNACM_HS")) { HK_S = atoi(getenv("DNACM_HS")); HK_GUCLU = 1; var = 1; }          /* güçlü çekirdeğin alanları */
    if (getenv("DNACM_HEK")) { HK_EK = atoi(getenv("DNACM_HEK")); HK_GUCLU = 1; var = 1; }
    if (getenv("DNACM_HSSEB")) { HK_SSEB = atoi(getenv("DNACM_HSSEB")); HK_GUCLU = 1; var = 1; }
    if (HK_RK != rk0 && HK_IB == ib0 && 2 * HK_RK < HK_IB) HK_IB = 2 * HK_RK;   /* kısa tohumda dizin doğrudan */
    return var;
}
static void hk_boyutlar(void) {
    for (int m = 0; m < HK_NCM; m++) { HK_DOG[m] = HK_ORD[m] <= 12; HK_TB[m] = HK_DOG[m] ? 2 * HK_ORD[m] : HK_HB; }
}
static uint64_t hk_plan(uint64_t n) {            /* dizi + tablolar (+ işaretçiler için dizin). Paketli kopya 0.20'den beri tutulmuyor ama payı
                                                    burada duruyor: tablo boyları ve dosyalar değişmesin diye; gerçek bellek n/4 bayt az */
    uint64_t s = n + EK_BAYT;
    hk_boyutlar();
    for (int m = 0; m < HK_NCM; m++) s += (uint64_t)sizeof(Yuva) << HK_TB[m];
    if (HK_NP) s += ((uint64_t)4 << HK_IB) * (uint64_t)HK_S + ((n >> 5) + 3) * 8;
    if (HK_GUCLU && (HK_EK & HKE_SSE)) s += (((uint64_t)3 << (2 * HK_SSEB)) + 3840) * AB * 2;
    return s;
}
static void hk_ad(char *b, size_t bn) {          /* bilgi satırı için ayar özeti */
    int k = snprintf(b, bn, "contexts=");
    for (int m = 0; m < HK_NCM && k < (int)bn; m++) k += snprintf(b + k, bn - (size_t)k, "%s%d", m ? "," : "", HK_ORD[m]);
    if (HK_NP && k < (int)bn) k += snprintf(b + k, bn - (size_t)k, " pointers=%d k=%d index=%d correction=%d", HK_NP, HK_RK, HK_IB, HK_XCM);
    if (HK_GUCLU && k < (int)bn) snprintf(b + k, bn - (size_t)k, " slots=%d extras=%d", HK_S, HK_EK);
}
static void hk_baslik_yaz(Tampon *h, int kimlik) {      /* kimlik 0 (açık alanlar), 1, 2 (seviye varsayılanı); tohum deseni varsa 2 -> 3, 0 -> 4;
                                                           güçlü çekirdek: 5 (seviye 3'ün varsayılanı), 6 (açık alanlar) */
    if (HK_GUCLU) {
        tb_bayt(h, kimlik ? 5 : 6);
        if (!kimlik) {
            tb_bayt(h, HK_NCM); for (int m = 0; m < HK_NCM; m++) tb_bayt(h, HK_ORD[m]);
            int u[12] = {HK_HB, HK_NP, HK_RK, HK_IB, HK_VT, HK_DW, HK_DT, HK_RC | HK_XCM << 1 | HK_AGAC << 2, HK_LIM, HK_CL >> 8, HK_CL & 255, HK_MSH};
            for (int i = 0; i < 12; i++) tb_bayt(h, u[i]);
            tb_bayt(h, HK_SMR); tb_bayt(h, HK_S); tb_bayt(h, HK_SSEB);
        }
        tb_bayt(h, HK_EK);
        tb_bayt(h, HSPW); if (HSPW) for (int k = 0; k < 4; k++) tb_bayt(h, (int)(HSPM >> (8 * k) & 255));   /* u8 açıklık (0: bitişik tohum); u32 maske */
        return;
    }
    tb_bayt(h, HSPW ? (kimlik == 2 ? 3 : 4) : kimlik);
    if (!kimlik) {
        tb_bayt(h, HK_NCM); for (int m = 0; m < HK_NCM; m++) tb_bayt(h, HK_ORD[m]);
        int u[12] = {HK_HB, HK_NP, HK_RK, HK_IB, HK_VT, HK_DW, HK_DT, HK_RC | HK_XCM << 1 | HK_AGAC << 2, HK_LIM, HK_CL >> 8, HK_CL & 255, HK_MSH};
        for (int i = 0; i < 12; i++) tb_bayt(h, u[i]);
        tb_bayt(h, HK_SMR);
    }
    if (HSPW) { tb_bayt(h, HSPW); for (int k = 0; k < 4; k++) tb_bayt(h, (int)(HSPM >> (8 * k) & 255)); }   /* u8 açıklık, u32 maske (küçük uçlu) */
}
static int hk_baslik_oku(Okur *o, uint64_t n) {  /* 0: geçersiz */
    const int kimlik = ok_bayt(o);
    HSPW = 0; HSPM = 0;
    if (kimlik < 0 || kimlik > 6) return 0;
    if (kimlik >= 1 && kimlik <= 3) hk_hazir(kimlik == 3 ? 2 : kimlik, n);     /* 3: seviye 2'nin varsayılanı + tohum deseni */
    else if (kimlik == 5) hk_hazir(3, n);                                    /* 5: seviye 3'ün varsayılanı (güçlü çekirdek) */
    else {                                                                   /* 0, 4, 6: açık alanlar (4: + tohum deseni; 6: güçlü çekirdek) */
        HK_GUCLU = kimlik == 6; HK_S = 1; HK_EK = 0; HK_SSEB = 6;
        HK_NCM = ok_bayt(o); if (HK_NCM < 1 || HK_NCM > HKM) return 0;
        for (int m = 0; m < HK_NCM; m++) HK_ORD[m] = ok_bayt(o);
        HK_HB = ok_bayt(o); HK_NP = ok_bayt(o); HK_RK = ok_bayt(o); HK_IB = ok_bayt(o); HK_VT = ok_bayt(o); HK_DW = ok_bayt(o); HK_DT = ok_bayt(o);
        { const int b = ok_bayt(o); if (b > 11) return 0; HK_RC = b & 1; HK_XCM = b >> 1 & 1; HK_AGAC = b >> 2; }
        HK_LIM = ok_bayt(o); HK_CL = ok_bayt(o) << 8; HK_CL |= ok_bayt(o); HK_MSH = ok_bayt(o); HK_SMR = ok_bayt(o);
        if (kimlik == 6) { HK_S = ok_bayt(o); HK_SSEB = ok_bayt(o); }
    }
    if (kimlik >= 5) {
        HK_EK = ok_bayt(o);
        HSPW = ok_bayt(o); if (HSPW) for (int k = 0; k < 4; k++) HSPM |= (uint32_t)ok_bayt(o) << (8 * k);
    } else if (kimlik >= 3) {
        HSPW = ok_bayt(o); for (int k = 0; k < 4; k++) HSPM |= (uint32_t)ok_bayt(o) << (8 * k);
        if (!HSPW) return 0;                                                 /* desen alanı yalnız aralıklı tohumda yazılır */
    }
    return !o->hata && hk_gecerli(n);
}
static inline uint32_t hk_kirp16(int32_t p) { return (uint32_t)(p < 32 ? 32 : p > 65503 ? 65503 : p); }
static void hk_kur(uint64_t n) {                 /* tabloları ayır ve ilk değerlerini ver */
    tablo_init(); hk_boyutlar();
    for (int m = 0; m < HK_NCM; m++) {
        const uint64_t ns = (uint64_t)1 << HK_TB[m];
        HT[m] = (Yuva *)buyuk(ns * sizeof(Yuva));
        for (uint64_t j = 0; j < ns; j++) yuva_sifirla(&HT[m][j]);
    }
    if (HK_NP) HIDX = (uint32_t *)buyuk(((uint64_t)4 << HK_IB) * (uint64_t)HK_S);
    (void)n;
    for (int s = 0; s < 2048; s++) {             /* isabet tabloları: q = (2pc+1)/18; ilk bit q + (1-q)/3, ikinci bit q / ilk */
        const uint32_t pc = (uint32_t)pop32((uint32_t)s & 255);
        HS0[s] = (uint16_t)(65535u * (2 * pc + 10) / 27); HS1[s] = (uint16_t)(65535u * (6 * pc + 3) / (4 * pc + 20));
    }
    for (int j = 0; j < 5 * 8 * 16; j++) HXT[j][0] = HXT[j][1] = HXT[j][2] = 32768;
    const int ek = HK_GUCLU ? ((HK_EK & HKE_KOD) ? NKD : 0) + ((HK_EK & HKE_YER) ? 5 : 0) : 0;   /* güçlü çekirdek: kodon ve yerel girdiler (ilk ağırlık 0) */
    const int nin = HK_NCM + HK_XCM + ek + HK_NP + 1;
    for (int s = 0; s < HKS; s++) {
        for (int j = 0; j < HKG; j++) HKW[s][j] = 0;
        for (int j = 0; j < HK_NCM; j++) HKW[s][j] = 26000;
        if (HK_XCM) HKW[s][HK_NCM] = 16000;
        for (int r = 0; r < HK_NP; r++) HKW[s][HK_NCM + HK_XCM + ek + r] = r ? 15000 : 30000;
        HKW[s][nin - 1] = 0;
    }
    HNA = 0; memset(HP, 0, sizeof HP);
    if (!HK_GUCLU) return;
    for (int s = 0; s < HKS; s++) {                /* güçlü çekirdeğin girdi sırası: ..., sabit, işaretçiler */
        HKW[s][nin - 1 - HK_NP] = 0;
        for (int r = 0; r < HK_NP; r++) HKW[s][nin - HK_NP + r] = r ? 15000 : 30000;
    }
    for (int s = 0; s < HKS2; s++) for (int j = 0; j < HKG; j++) HKW2[s][j] = HKW[0][j];
    for (int d = 0; d < 3; d++) {
        HYL0a[d] = HYL0b[d] = 32768;
        for (int c = 0; c < 4; c++) HYL1[c][d] = 32768;
        for (int c = 0; c < 16; c++) HYL2[c][d] = 32768;
        for (int c = 0; c < 64; c++) HYL3[c][d] = 32768;
    }
    if (HK_EK & HKE_KOD) {
        for (int k = 0; k < NKD; k++) for (int c = 0; c < (KDS << (2 * KDO[k])); c++) KDT[k][c][0] = KDT[k][c][1] = KDT[k][c][2] = 32768;
        for (int q = 0; q < KDS; q++) KDPU[q] = 2 << 16;
        for (int j = 0; j < 4096; j++) KDL[j] = (16 << 16) - lg2((uint64_t)(16 * j + 8));
        KDL[4096] = KDL[4095];                     /* güçlü çekirdekte kodon olasılıkları kırpılmaz (0…65472): 65536 - 0 da tabloya düşer */
    }
    if (HK_EK & HKE_SSE) {
        const size_t n1 = (size_t)3 << (2 * HK_SSEB), n2 = 3840;
        HAPM = (uint16_t *)malloc(n1 * AB * sizeof(uint16_t)); HAPM2 = (uint16_t *)malloc(n2 * AB * sizeof(uint16_t));
        if (!HAPM || !HAPM2) { fprintf(stderr, "out of memory\n"); exit(1); }
        for (int j = 0; j < AB; j++) {
            const uint16_t v = (uint16_t)hk_kirp16(sq((j - 16) * 128));
            for (size_t c = 0; c < n1; c++) HAPM[c * AB + j] = v;
            for (size_t c = 0; c < n2; c++) HAPM2[c * AB + j] = v;
        }
    }
}
static void hk_temizle(void) {
    for (int m = 0; m < HKM; m++) { free(HT[m]); HT[m] = NULL; }
    free(HIDX); HIDX = NULL; HW2 = NULL;
    free(HAPM); free(HAPM2); HAPM = NULL; HAPM2 = NULL;
}

#ifdef ZAMAN                                      /* -DZAMAN: hızlı çekirdeğin aşama süreleri (stderr) */
static double HK_Z;
#define HK_ZBAS() (HK_Z = simdi())
#define HK_ZBIT(ad) (fprintf(stderr, "TIME %-10s %.3f s (%.3f s since start)\n", ad, simdi() - HK_Z, simdi() - T0), HK_Z = simdi())
#else
#define HK_ZBAS() ((void)0)
#define HK_ZBIT(ad) ((void)0)
#endif
/* kodlayıcı: enc()/dec() ile aynı aritmetik; durum yerelde, G/Ç 64 KB'lık tamponla (fo / fi) */
typedef struct { uint32_t x1, x2, xx; uint8_t *b; size_t n, i; int son, hata; } HKod;
static void hk_bosalt(HKod *k) { if (k->i && fwrite(k->b, 1, k->i, fo) != k->i) k->hata = 1; k->i = 0; }
static uint32_t hk_doldur(HKod *k) {             /* giriş bittiyse 0 (açıcı eksik baytları 0 okur) */
    if (k->son) return 0;
    k->n = fread(k->b, 1, HKB, fi); k->i = 0;
    if (!k->n) { k->son = 1; return 0; }
    return k->b[k->i++];
}
static inline uint32_t hk_gir(HKod *k) { return k->i < k->n ? k->b[k->i++] : hk_doldur(k); }
static inline int hk_kod(HKod *k, int mode, int y, uint32_t p16) {
    const uint32_t xm = k->x1 + (uint32_t)(((uint64_t)(k->x2 - k->x1) * p16) >> 16);
    if (mode) y = k->xx <= xm;
    if (y) k->x2 = xm; else k->x1 = xm + 1;
    while (((k->x1 ^ k->x2) & 0xff000000u) == 0) {
        if (!mode) { if (k->i == HKB) hk_bosalt(k); k->b[k->i++] = (uint8_t)(k->x2 >> 24); }
        k->x1 <<= 8; k->x2 = (k->x2 << 8) | 255;
        if (mode) k->xx = (k->xx << 8) | hk_gir(k);
    }
    return y;
}
static inline uint32_t hk_karistir(int32_t *w, const int32_t *x, int nin) {   /* -> P(bit = 1), Q16, [32, 65503] */
    int64_t d = 0;
    for (int j = 0; j < nin; j++) d += (int64_t)w[j] * x[j];
    d = asr64(d, 16);
    if (d > SQL) d = SQL;
    if (d < -SQL) d = -SQL;
    int32_t p = sq((int32_t)d);
    if (p < 32) p = 32;
    if (p > 65503) p = 65503;
    return (uint32_t)p;
}
static inline void hk_ogren(int32_t *w, const int32_t *x, int nin, int y, uint32_t p16) {
    const int msh = HK_MSH;                     /* yerel kopya: döngü vektörleşsin (|w| <= 2^24, |x err| < 2^28: 32 bit yeter; sonuç aynı) */
    const int32_t err = (y << 16) - (int32_t)p16, yar = 1 << (msh - 1);
    for (int j = 0; j < nin; j++) {
        const int32_t v = w[j] + asr32(x[j] * err + yar, msh);
        w[j] = v > HKW_LIM ? HKW_LIM : v < -HKW_LIM ? -HKW_LIM : v;
    }
}

static int hk_calis(int mode, uint64_t *seq, uint64_t n) {       /* mode 0: sıkıştır (fo'ya), 1: aç (fi'den); 0: G/Ç hatası */
    HW2 = seq;
    const int ncm = HK_NCM, np = HK_NP, xcm = HK_XCM, nin = ncm + xcm + np + 1, pb = ncm + xcm;
    const uint64_t KMASK = HK_RK >= 32 ? ~(uint64_t)0 : (((uint64_t)1 << (2 * HK_RK)) - 1);
    const uint32_t dmask = HK_DW >= 32 ? 0xFFFFFFFFu : (((uint32_t)1 << HK_DW) - 1);
    const int dogrudan = 2 * HK_RK <= HK_IB;
    int HBT[4], LBT[4], SYM[2][2];
    for (int s = 0; s < 4; s++) {
        if (HK_AGAC == 0) { HBT[s] = (s ^ (s >> 1)) & 1; LBT[s] = s >> 1; }
        else if (HK_AGAC == 1) { HBT[s] = s >> 1; LBT[s] = s & 1; }
        else { HBT[s] = s & 1; LBT[s] = s >> 1; }
        SYM[HBT[s]][LBT[s]] = s;
    }
    uint64_t DM[HKM], CMK[HKM], grp[HKM] = {0}, grpn[HKM] = {0};
    uint16_t chk[HKM] = {0}, chkn[HKM] = {0};
    for (int m = 0; m < ncm; m++) {
        DM[m] = ((uint64_t)1 << HK_TB[m]) - 1;
        CMK[m] = ((uint64_t)1 << (2 * (HK_ORD[m] - 1))) - 1;
    }
    HKod K; memset(&K, 0, sizeof K);
    K.x2 = 0xffffffffu; K.b = (uint8_t *)malloc(HKB);
    if (!K.b) { fprintf(stderr, "out of memory\n"); exit(1); }
    if (mode) for (int j = 0; j < 4; j++) K.xx = (K.xx << 8) | hk_gir(&K);
    uint64_t H = 0, rck = 0, kprev = 0, rprev = 0, rcw = 0;      /* rcw: son bazların ters-tümleyeni, en yeni baz en üstte */
    const int hsp = HSPW != 0, HW = hsp ? HSPW : HK_RK;          /* tohumun açıklığı */
    uint64_t kn = 0, rn = 0; int knvar = 0;                      /* aralıklı tohum: bir sonraki adımın anahtarları, yeni baz hariç */
    hsp_kur();
    uint32_t pf = 0, pr = 0; int kvar = 0;
    const uint64_t adim = n / 1000 + 1; uint64_t sonraki = adim;
    for (uint64_t i = 0; i < n; i++) {
        if (i == sonraki) { ilerleme(i, n, mode ? "decompressing" : "compressing"); sonraki += adim; }
        Yuva *sl[HKM];
        for (int m = 0; m < ncm; m++) {
            if (HK_DOG[m]) sl[m] = &HT[m][H & DM[m]];
            else {
                Yuva *s = &HT[m][(grp[m] << 2) | (H & 3)];
                if (s->chk != chk[m]) { yuva_sifirla(s); s->chk = chk[m]; }
                sl[m] = s;
            }
        }
        for (int m = 0; m < ncm; m++) {                           /* sonraki adımların yuvalarını önceden getir */
            if (HK_DOG[m]) {
                const Yuva *q = &HT[m][(H << 4) & DM[m]];
                ONAL(&HT[m][(H << 2) & DM[m]]); ONAL(q); ONAL((const char *)q + 64);
            } else {
                const uint64_t h = hsh(H & CMK[m], HK_ORD[m]);
                grpn[m] = h >> (64 - (HK_TB[m] - 2)); chkn[m] = (uint16_t)((h >> 8) | 1);
                ONAL(&HT[m][grpn[m] << 2]);
            }
        }
        /* işaretçilerin tahminleri */
        int ps[HKP], phb[HKP], plb[HKP], pst[HKP]; int32_t s0[HKP], s1[HKP];
        const int na = HNA;
        for (int r = 0; r < na; r++) {
            int b = DZ(seq, HP[r].pos); if (HP[r].yon < 0) b = 3 - b;
            ps[r] = b; phb[r] = HBT[b]; plb[r] = LBT[b];
            pst[r] = hk_duzey(HP[r].gec, HP[r].kosu) << 8 | (int)(HP[r].gec & 255);
            s0[r] = ST16[HS0[pst[r]] >> 4]; s1[r] = ST16[HS1[pst[r]] >> 4];
        }
        const int duz0 = na ? pst[0] >> 8 : 0;
        uint16_t *xs = HXT[((na ? ps[0] : 4) * 8 + duz0) * 16 + (int)(H & 15)];
        const int kay = np ? 1 : 0;                                /* işaretçi yokken kümeyi en yüksek dereceli modelin sayacı seçer */
        const int sel = na ? (na > 3 ? 3 : na) * 8 + duz0 : (sl[ncm - 1]->p[0] & 15) >> kay;
        int sym = mode ? 0 : DZ(seq, i);
        int32_t x[HKG];
        /* 1. düğüm */
        for (int m = 0; m < ncm; m++) x[m] = ST16[sl[m]->p[0] >> 4];
        if (xcm) x[ncm] = ST16[xs[0] >> 4];
        for (int r = 0; r < np; r++) x[pb + r] = r < na ? (phb[r] ? s0[r] : -s0[r]) : 0;
        x[nin - 1] = 256;
        int32_t *w = HKW[sel];
        uint32_t p16 = hk_karistir(w, x, nin);
        const int y0 = hk_kod(&K, mode, HBT[sym], p16);
        hk_ogren(w, x, nin, y0, p16);
        /* 2. düğüm */
        const int nd = 1 + y0;
        for (int m = 0; m < ncm; m++) x[m] = ST16[sl[m]->p[nd] >> 4];
        if (xcm) x[ncm] = ST16[xs[nd] >> 4];
        for (int r = 0; r < np; r++) x[pb + r] = (r < na && phb[r] == y0) ? (plb[r] ? s1[r] : -s1[r]) : 0;
        const int sel2 = na ? sel : (sl[ncm - 1]->p[nd] & 15) >> kay;
        w = HKW[32 + (nd - 1) * 64 + sel2 * 2 + (na && phb[0] == y0)];
        p16 = hk_karistir(w, x, nin);
        const int y1 = hk_kod(&K, mode, LBT[sym], p16);
        hk_ogren(w, x, nin, y1, p16);
        sym = SYM[y0][y1];
        /* güncelle */
        for (int m = 0; m < ncm; m++) { yuva_gun(sl[m], 0, y0); yuva_gun(sl[m], nd, y1); grp[m] = grpn[m]; chk[m] = chkn[m]; }
        if (xcm) { hk_oran(&xs[0], y0, 5); hk_oran(&xs[nd], y1, 5); }
        if (mode) DZ_KOY(seq, i, sym);
        H = H << 2 | (uint64_t)sym;
        if (!np) continue;
        int k = 0;
        for (int r = 0; r < na; r++) {
            const int ok0 = phb[r] == y0, isabet = ps[r] == sym;
            hk_oran(&HS0[pst[r]], ok0, HK_SMR);
            if (ok0) hk_oran(&HS1[pst[r]], plb[r] == y1, HK_SMR);
            Isr q = HP[r];
            q.gec = q.gec << 1 | (uint32_t)isabet; q.kosu = isabet ? q.kosu + 1 : 0; q.pos += q.yon; q.puan = pop32(q.gec);
            if (q.pos < 0 || pop32(q.gec & dmask) < HK_DT) continue;   /* dizinin başına vardı ya da isabeti düştü: bırak */
            HP[k++] = q;
        }
        HNA = k;
        for (int r = 1; r < k; r++) if (HP[r].puan > HP[r - 1].puan) { Isr t = HP[r]; HP[r] = HP[r - 1]; HP[r - 1] = t; }
        rck = (rck >> 2) | ((uint64_t)(3 - sym) << (2 * (HK_RK - 1)));
        rcw = (rcw >> 2) | ((uint64_t)(3 - sym) << 62);
        if (i < 48) continue;
        if (pf) {                                                  /* ileri aday: x[i] <-> y[pf + 1] */
            const int64_t e1 = (int64_t)pf + 1;
            if (e1 >= 31 && e1 < (int64_t)i) {
                const uint32_t g = cevir32(esit32(hk_pakk((int64_t)i - 31), hk_pakk(e1 - 31)));
                if (pop32(g) >= HK_VT) hk_isr_kur(e1 + 1, 1, g);
            }
        }
        if (pr) {                                                  /* ters-tümleyen aday: x[i - t] <-> 3 - y[b0 + t] */
            const int64_t b0 = (int64_t)pr - HW - 2;
            if (b0 >= 1) {
                const uint32_t g = esit32(cevir_grup(hk_pakk((int64_t)i - 31)), ~hk_pakk_o(b0, (int64_t)i));
                if (pop32(g) >= HK_VT) hk_isr_kur(b0 - 1, -1, g);
            }
        }
        if (kvar) {                                                /* bir önceki adımın tohumları: oku, dizine yaz */
            pf = HIDX[kprev]; HIDX[kprev] = (uint32_t)i;
            pr = HK_RC ? HIDX[rprev] : 0;
            if (pf) ONAL(&HW2[((uint64_t)pf - 30) >> 5]);
            if (pr > (uint32_t)HW + 2) ONAL(&HW2[((uint64_t)pr - (uint64_t)HW - 2) >> 5]);
        }
        if (hsp) {                         /* aralıklı tohum: pencereden maskeyle seçilen bazlar; ters-tümleyen pencere aynı maskeyle */
            /* yeni baz ileri anahtarın en altına, ters-tümleyen anahtarın en üstüne girer (maskenin iki ucu hep 1): anahtarlar bir önceki
             * adımda toplanan kn, rn'ye yeni bazı eklemekle bulunur; adım başına iki toplama (kn, rn bir sonraki adımın gözlerini de verir) */
            const uint64_t kf = knvar ? kn | (uint64_t)sym : hsp_topla(H);
            const uint64_t kr = knvar ? rn | ((uint64_t)(3 - sym) << (2 * (HK_RK - 1))) : hsp_topla(rcw >> (64 - 2 * HW));
            kn = hsp_topla(H << 2); rn = hsp_topla((rcw >> 2) >> (64 - 2 * HW)); knvar = 1;
            kprev = dogrudan ? kf : hsh(kf, HK_RK) >> (64 - HK_IB);
            rprev = dogrudan ? kr : hsh(kr, HK_RK) >> (64 - HK_IB);
        } else {
            kprev = dogrudan ? (H & KMASK) : hsh(H & KMASK, HK_RK) >> (64 - HK_IB);
            rprev = dogrudan ? rck : hsh(rck, HK_RK) >> (64 - HK_IB);
        }
        kvar = 1;
        ONAL(&HIDX[kprev]); if (HK_RC) ONAL(&HIDX[rprev]);
        if (dogrudan && hsp) {             /* aralıklı tohumda aynı önden getirme: yeni baz anahtarın en altına (ileri) / en üstüne (ters) girer */
            ONAL(&HIDX[kn]);
            if (HK_RC) for (uint64_t s2 = 0; s2 < 4; s2++) ONAL(&HIDX[rn | ((3 - s2) << (2 * (HK_RK - 1)))]);
        } else if (dogrudan) {             /* iki adım sonranın gözleri (çıktıyı değiştirmez; chr21 -2'de ~%12 hız): ileri tohumun
                                              4 olası devamı tek satırda, ters-tümleyeninki 4 ayrı satırda */
            ONAL(&HIDX[(H << 2) & KMASK]);
            if (HK_RC) for (uint64_t s2 = 0; s2 < 4; s2++) ONAL(&HIDX[(rck >> 2) | ((3 - s2) << (2 * (HK_RK - 1)))]);
        }
    }
    if (!mode) { hk_bosalt(&K); x1 = K.x1; x2 = K.x2; OB = NULL; kod_bitir(); }
    if (!SESSIZ && isatty(2)) fprintf(stderr, "\n");
    const int hata = K.hata;
    free(K.b);
    return !hata;
}

/* ==================== güçlü hızlı çekirdek (seviye 3; biçim 4, kimlik 5 ve 6) ====================
 * Hızlı çekirdeğin aynı bağlam modelleri ve işaretçileri, şu eklerle (HK_EK bitleri; hepsi başlıkta):
 *   - dizin kovasında HK_S yuva (her tohumun son HK_S konumu aday olur), en çok HKP işaretçi;
 *   - HKE_IND: ıskalayan işaretçi ±1, ±2 kaydırılmış hizada son 8 bazı tutuyorsa oraya taşınır (küçük ekleme/silme);
 *   - HKE_MX2: ikinci karıştırıcı (ağırlık kümesi: düğüm x son baz x hata sınıfı x işaretçi var mı), iki çıktının ortalaması;
 *   - HKE_SSE: iki olasılık düzeltme tablosu (son HK_SSEB baz; en iyi işaretçinin durumu), son olasılık (2p + a1 + a2) / 4;
 *   - HKE_KOD: ana modelin kodon modeli (aynı tablolar ve hipotez izleme; düğümler bu çekirdeğin ikilisine göre);
 *   - HKE_YER: hızlı uyarlanan yerel bileşim (0. derece iki hız, 1., 2., 3. derece), beş girdi.
 * Girdi sırası: modeller, düzeltme tablosu, kodon (3), yerel (5), sabit, etkin işaretçiler (etkin olmayanın girdisi 0'dır: toplanmaz). */
#if defined(__GNUC__) || defined(__clang__)
#define HEP_SATIRICI static inline __attribute__((always_inline))   /* çağrı yerine gömülsün (yalnız hız; sonuç aynı) */
#else
#define HEP_SATIRICI static inline
#endif
/* Girdi sayısı nv 8'in katıdır (fazlası 0: toplamı ve ağırlıkları değiştirmez); sekizlik öbekler derleyicide vektör komutlarına dönüşür. */
HEP_SATIRICI int32_t hk_nokta(const int32_t *restrict w, const int32_t *restrict x, int nv) {      /* -> karıştırıcı toplamı, Q8, |d| <= SQL */
    int64_t d = 0;
#ifdef HKG_SKALER
    for (int j = 0; j < nv; j++) { if (!x[j]) continue; d += (int64_t)w[j] * x[j]; }
#else
    for (int j = 0; j < nv; j += 8) for (int t = 0; t < 8; t++) d += (int64_t)w[j + t] * x[j + t];
#endif
    d = asr64(d, 16);
    return (int32_t)(d > SQL ? SQL : d < -SQL ? -SQL : d);
}
HEP_SATIRICI void hk_ogren_g(int32_t *restrict w, const int32_t *restrict x, int nv, int32_t err, int msh) {   /* hk_ogren ile aynı kural */
    const int32_t yar = 1 << (msh - 1);
#ifdef HKG_SKALER
    for (int j = 0; j < nv; j++) { if (!x[j]) continue; const int32_t v = w[j] + asr32(x[j] * err + yar, msh); w[j] = v > HKW_LIM ? HKW_LIM : v < -HKW_LIM ? -HKW_LIM : v; }
#else
    for (int j = 0; j < nv; j += 8) for (int t = 0; t < 8; t++) {
        const int32_t v = w[j + t] + asr32(x[j + t] * err + yar, msh);
        w[j + t] = v > HKW_LIM ? HKW_LIM : v < -HKW_LIM ? -HKW_LIM : v;
    }
#endif
}
#define hk_kirp hk_kirp16
HEP_SATIRICI int hk_dugum(HKod *K, int mode, int ybit, const int32_t *x, int nin, int32_t *wa, int32_t *wb, uint16_t *a1, uint16_t *a2, int32_t *ehat) {
    const int32_t da = hk_nokta(wa, x, nin); const uint32_t pa = hk_kirp(sq(da));
    int32_t dd = da; uint32_t pb2 = 0, pm = pa;
    if (wb) { const int32_t db = hk_nokta(wb, x, nin); pb2 = hk_kirp(sq(db)); dd = asr32(da + db, 1); pm = hk_kirp(sq(dd)); }
    uint32_t pk = pm; int32_t j1 = 0, w1 = 0;
    if (a1) {
        const int32_t u = (dd > 2047 ? 2047 : dd < -2047 ? -2047 : dd) + 2048; j1 = u >> 7; w1 = u & 127;
        const uint32_t v1 = ((uint32_t)a1[j1] * (uint32_t)(128 - w1) + (uint32_t)a1[j1 + 1] * (uint32_t)w1) >> 7,
                       v2 = ((uint32_t)a2[j1] * (uint32_t)(128 - w1) + (uint32_t)a2[j1 + 1] * (uint32_t)w1) >> 7;
        pk = hk_kirp((int32_t)((2 * pm + v1 + v2 + 2) >> 2));
    }
    const int y = hk_kod(K, mode, ybit, pk);
    { int32_t ae = (y << 16) - (int32_t)pk; if (ae < 0) ae = -ae; *ehat += asr32(ae - *ehat, 6); }
    hk_ogren_g(wa, x, nin, (y << 16) - (int32_t)pa, HK_MSH);
    if (wb) hk_ogren_g(wb, x, nin, (y << 16) - (int32_t)pb2, HK_MSH);
    if (a1) {
        const int32_t hd = y ? 65535 : 0, wl = 128 - w1;      /* iki komşu göze, uzaklıkla ağırlıklı; hız en çok 1/64 */
        a1[j1] = (uint16_t)(a1[j1] + asr32((hd - a1[j1]) * wl, 13)); a1[j1 + 1] = (uint16_t)(a1[j1 + 1] + asr32((hd - a1[j1 + 1]) * w1, 13));
        a2[j1] = (uint16_t)(a2[j1] + asr32((hd - a2[j1]) * wl, 13)); a2[j1 + 1] = (uint16_t)(a2[j1 + 1] + asr32((hd - a2[j1 + 1]) * w1, 13));
    }
    return y;
}
/* NS (kova başına yuva) ve ek (HK_EK) çağıranda sabit verilirse derleyici o değerlere özel kod üretir (yalnız hız; sonuç aynı). */
HEP_SATIRICI int hk_calis_gx(int mode, uint64_t *seq, uint64_t n, const int NS, const int ek) {   /* mode 0: sıkıştır (fo'ya), 1: aç (fi'den); 0: G/Ç hatası */
    HW2 = seq;
    const int ncm = HK_NCM, xcm = HK_XCM;
    const int mx2 = ek & HKE_MX2, sse = ek & HKE_SSE, ind = ek & HKE_IND, kod = ek & HKE_KOD, yer = ek & HKE_YER;
    const int ikod = ncm + xcm, iyer = ikod + (kod ? NKD : 0), isab = iyer + (yer ? 5 : 0), pb = isab + 1;
    const uint64_t KMASK = HK_RK >= 32 ? ~(uint64_t)0 : (((uint64_t)1 << (2 * HK_RK)) - 1), NSu = (uint64_t)NS;
    const uint64_t SSEM = ((uint64_t)1 << (2 * HK_SSEB)) - 1;
    const uint32_t dmask = HK_DW >= 32 ? 0xFFFFFFFFu : (((uint32_t)1 << HK_DW) - 1);
    const int dogrudan = 2 * HK_RK <= HK_IB;
    static const int YRH[5] = {4, 6, 4, 4, 5}, SH[4] = {1, -1, 2, -2};
    int HBT[4], LBT[4], SYM[2][2];
    for (int s = 0; s < 4; s++) {
        if (HK_AGAC == 0) { HBT[s] = (s ^ (s >> 1)) & 1; LBT[s] = s >> 1; }
        else if (HK_AGAC == 1) { HBT[s] = s >> 1; LBT[s] = s & 1; }
        else { HBT[s] = s & 1; LBT[s] = s >> 1; }
        SYM[HBT[s]][LBT[s]] = s;
    }
    uint64_t DM[HKM], CMK[HKM], grp[HKM] = {0}, grpn[HKM] = {0};
    uint16_t chk[HKM] = {0}, chkn[HKM] = {0};
    for (int m = 0; m < ncm; m++) {
        DM[m] = ((uint64_t)1 << HK_TB[m]) - 1;
        CMK[m] = ((uint64_t)1 << (2 * (HK_ORD[m] - 1))) - 1;
    }
    HKod K; memset(&K, 0, sizeof K);
    K.x2 = 0xffffffffu; K.b = (uint8_t *)malloc(HKB);
    if (!K.b) { fprintf(stderr, "out of memory\n"); exit(1); }
    if (mode) for (int j = 0; j < 4; j++) K.xx = (K.xx << 8) | hk_gir(&K);
    uint64_t H = 0, rck = 0, kprev = 0, rprev = 0, rcw = 0;      /* rcw: son bazların ters-tümleyeni, en yeni baz en üstte */
    const int hsp = HSPW != 0, HW = hsp ? HSPW : HK_RK;          /* tohumun açıklığı */
    uint64_t kn = 0, rn = 0; int knvar = 0;
    hsp_kur();
    uint32_t pfv[HKSL] = {0}, prv[HKSL] = {0}; int kvar = 0, i3 = 0, kdhip = 0;
    int KSIN[3][KDS], KCM[KDS][NKD];                             /* kodon: hipotezin sınıfı (i mod 3'e göre); karşı zincirin sınıfı (dereceye göre) */
    for (int t = 0; t < 3; t++) for (int q = 0; q < KDS; q++) KSIN[t][q] = kd_sinif(q, t);
    for (int c = 0; c < KDS; c++) for (int k = 0; k < NKD; k++) KCM[c][k] = c == 6 ? 6 : (1 - c / 3) * 3 + (2 - ((c % 3 - KDO[k]) % 3 + 3) % 3);
    int32_t ehat = 26214;                                        /* kodlama hatasının üstel ortalaması (0,4), Q16 */
    const uint64_t adim = n / 1000 + 1; uint64_t sonraki = adim;
    for (uint64_t i = 0; i < n; i++) {
        if (i == sonraki) { ilerleme(i, n, mode ? "decompressing" : "compressing"); sonraki += adim; }
        Yuva *sl[HKM];
        for (int m = 0; m < ncm; m++) {
            if (HK_DOG[m]) sl[m] = &HT[m][H & DM[m]];
            else {
                Yuva *s = &HT[m][(grp[m] << 2) | (H & 3)];
                if (s->chk != chk[m]) { yuva_sifirla(s); s->chk = chk[m]; }
                sl[m] = s;
            }
        }
        for (int m = 0; m < ncm; m++) {                           /* sonraki adımların yuvalarını önceden getir */
            if (HK_DOG[m]) {
                const Yuva *q = &HT[m][(H << 4) & DM[m]];
                ONAL(&HT[m][(H << 2) & DM[m]]); ONAL(q); ONAL((const char *)q + 64);
            } else {
                const uint64_t h = hsh(H & CMK[m], HK_ORD[m]);
                grpn[m] = h >> (64 - (HK_TB[m] - 2)); chkn[m] = (uint16_t)((h >> 8) | 1);
                ONAL(&HT[m][grpn[m] << 2]);
            }
        }
        /* işaretçilerin tahminleri */
        int ps[HKP], phb[HKP], plb[HKP], pst[HKP]; int32_t s0[HKP], s1[HKP];
        const int na = HNA;
        for (int r = 0; r < na; r++) {
            int b = DZ(seq, HP[r].pos); if (HP[r].yon < 0) b = 3 - b;
            ps[r] = b; phb[r] = HBT[b]; plb[r] = LBT[b];
            pst[r] = hk_duzey(HP[r].gec, HP[r].kosu) << 8 | (int)(HP[r].gec & 255);
            s0[r] = ST16[HS0[pst[r]] >> 4]; s1[r] = ST16[HS1[pst[r]] >> 4];
        }
        const int duz0 = na ? pst[0] >> 8 : 0, na3 = na > 3 ? 3 : na, ps0 = na ? ps[0] : 4;
        uint16_t *xs = HXT[(ps0 * 8 + duz0) * 16 + (int)(H & 15)];
        const int sel = na ? na3 * 8 + duz0 : (sl[ncm - 1]->p[0] & 15) >> 1;
        const int hl4 = ehat < 9830 ? 0 : ehat < 19660 ? 1 : ehat < 26214 ? 2 : 3;      /* hata sınıfı: 0,15 0,30 0,40 */
        const int sel2 = (int)(H & 3) * 8 + hl4 * 2 + (na != 0);
        const size_t ac1 = (size_t)(H & SSEM) * 3, ac2 = (size_t)(((ps0 * 8 + duz0) * 4 + na3) * 4 + (int)(H & 3)) * 6;
        int kds = 0; uint16_t *kdp[NKD] = {0};
        int kdhip_s = 0;
        if (kod) {                                 /* sınıf: bir önceki bazdan önceki puanlarla seçilen hipotez (seçim kodlama zincirinin dışında kalır) */
            kds = KSIN[i3][kdhip];
            for (int q = 1; q < KDS; q++) if (KDPU[q] < KDPU[kdhip_s]) kdhip_s = q;
            for (int k = 0; k < NKD; k++) kdp[k] = KDT[k][((uint64_t)kds << (2 * KDO[k])) + (H & (((uint64_t)1 << (2 * KDO[k])) - 1))];
        }
        uint16_t *yl[5] = {HYL0a, HYL0b, HYL1[H & 3], HYL2[H & 15], HYL3[H & 63]};
        int sym = mode ? 0 : DZ(seq, i);
        int32_t x[HKG];
        const int nin = (pb + na + 7) & ~7;                        /* 8'in katına tamamlanır */
        for (int j = pb + na; j < nin; j++) x[j] = 0;
        /* 1. düğüm */
        for (int m = 0; m < ncm; m++) x[m] = ST16[sl[m]->p[0] >> 4];
        if (xcm) x[ncm] = ST16[xs[0] >> 4];
        if (kod) for (int k = 0; k < NKD; k++) x[ikod + k] = ST16[kdp[k][0] >> 4];
        if (yer) for (int k = 0; k < 5; k++) x[iyer + k] = ST16[yl[k][0] >> 4];
        for (int r = 0; r < na; r++) x[pb + r] = phb[r] ? s0[r] : -s0[r];
        x[isab] = 256;
        const int y0 = hk_dugum(&K, mode, HBT[sym], x, nin, HKW[sel], mx2 ? HKW2[sel2] : NULL,
                                sse ? &HAPM[ac1 * AB] : NULL, sse ? &HAPM2[ac2 * AB] : NULL, &ehat);
        /* 2. düğüm */
        const int nd = 1 + y0, uy = na && phb[0] == y0;
        for (int m = 0; m < ncm; m++) x[m] = ST16[sl[m]->p[nd] >> 4];
        if (xcm) x[ncm] = ST16[xs[nd] >> 4];
        if (kod) for (int k = 0; k < NKD; k++) x[ikod + k] = ST16[kdp[k][nd] >> 4];
        if (yer) for (int k = 0; k < 5; k++) x[iyer + k] = ST16[yl[k][nd] >> 4];
        for (int r = 0; r < na; r++) x[pb + r] = phb[r] == y0 ? (plb[r] ? s1[r] : -s1[r]) : 0;
        const int selb = na ? sel : (sl[ncm - 1]->p[nd] & 15) >> 1;
        const int y1 = hk_dugum(&K, mode, LBT[sym], x, nin, HKW[32 + (nd - 1) * 64 + selb * 2 + uy], mx2 ? HKW2[32 * nd + sel2] : NULL,
                                sse ? &HAPM[(ac1 + (size_t)nd) * AB] : NULL, sse ? &HAPM2[(ac2 + (size_t)(nd * 2 + uy)) * AB] : NULL, &ehat);
        sym = SYM[y0][y1];
        /* güncelle */
        for (int m = 0; m < ncm; m++) { yuva_gun(sl[m], 0, y0); yuva_gun(sl[m], nd, y1); grp[m] = grpn[m]; chk[m] = chkn[m]; }
        if (xcm) { hk_oran(&xs[0], y0, 5); hk_oran(&xs[nd], y1, 5); }
        if (yer) for (int k = 0; k < 5; k++) { hk_oran(&yl[k][0], y0, YRH[k]); hk_oran(&yl[k][nd], y1, YRH[k]); }
        if (kod) {
            const uint64_t km = ((uint64_t)1 << (2 * KDO[KDP])) - 1;
            int32_t mal[KDS];
            for (int c = 0; c < KDS; c++) {                /* her sınıfın bu bazdaki maliyeti (bit, Q16) */
                const uint16_t *t = KDT[KDP][((uint64_t)c << (2 * KDO[KDP])) + (H & km)];
                mal[c] = KDL[(y0 ? t[0] : 65536 - t[0]) >> 4] + KDL[(y1 ? t[nd] : 65536 - t[nd]) >> 4];
            }
            for (int q = 0; q < KDS; q++) KDPU[q] += asr32(mal[KSIN[i3][q]] - KDPU[q], KDU);
            kdhip = kdhip_s;
            for (int k = 0; k < NKD; k++) { hk_oran(&kdp[k][0], y0, KDH); hk_oran(&kdp[k][nd], y1, KDH); }
        }
        if (mode) DZ_KOY(seq, i, sym);
        H = H << 2 | (uint64_t)sym;
        rck = (rck >> 2) | ((uint64_t)(3 - sym) << (2 * (HK_RK - 1)));
        rcw = (rcw >> 2) | ((uint64_t)(3 - sym) << 62);
        if (kod) {                                         /* karşı zincirin sınıfına ters-tümleyen güncelleme (ana modeldeki gibi) */
            for (int k = 0; k < NKD; k++) {
                const int kk = KDO[k];
                if (i < (uint64_t)kk) continue;
                const int s2 = 3 - (int)((H >> (2 * kk)) & 3);
                uint16_t *t = KDT[k][((uint64_t)KCM[kds][k] << (2 * kk)) + (rcw >> (64 - 2 * kk))];
                hk_oran(&t[0], HBT[s2], KDH); hk_oran(&t[1 + HBT[s2]], LBT[s2], KDH);
            }
            i3 = i3 == 2 ? 0 : i3 + 1;
        }
        const uint64_t simdiki = i >= 31 ? hk_pakk((int64_t)i - 31) : 0;   /* son 32 baz, en eskisi en altta */
        int k = 0;
        for (int r = 0; r < na; r++) {
            const int ok0 = phb[r] == y0, isabet = ps[r] == sym;
            hk_oran(&HS0[pst[r]], ok0, HK_SMR);
            if (ok0) hk_oran(&HS1[pst[r]], plb[r] == y1, HK_SMR);
            Isr q = HP[r];
            q.gec = q.gec << 1 | (uint32_t)isabet; q.kosu = isabet ? q.kosu + 1 : 0; q.pos += q.yon; q.puan = pop32(q.gec);
            if (ind && !isabet && pop32(q.gec & 15) <= 2) {        /* son dört bazda en az iki ıska: kaydırılmış hizayı dene */
                const uint32_t son8 = (uint32_t)(simdiki >> 48), tson8 = (uint32_t)(~H & 0xFFFF);
                for (int a = 0; a < 4; a++) {
                    const int64_t qq = q.pos + SH[a]; uint32_t g;
                    if (q.yon > 0) {
                        if (qq < 32 || qq > (int64_t)i || (uint32_t)(hk_pakk(qq - 8) & 0xFFFF) != son8) continue;
                        g = cevir32(esit32(simdiki, hk_pakk(qq - 32)));
                    } else {
                        if (qq < 0 || qq + 8 > (int64_t)i || (uint32_t)(hk_pakk(qq + 1) & 0xFFFF) != tson8) continue;
                        g = esit32(cevir_grup(simdiki), ~hk_pakk_o(qq + 1, (int64_t)i));
                    }
                    int var = 0;
                    for (int t = 0; t < k; t++) var |= HP[t].pos == qq && HP[t].yon == q.yon;
                    for (int t = r + 1; t < na; t++) var |= HP[t].pos + HP[t].yon == qq && HP[t].yon == q.yon;
                    if (var) continue;
                    q.pos = qq; q.gec = g; q.puan = pop32(g);
                    { uint32_t tt = ~g, kk = 0; while (kk < 32 && !(tt & 1)) { tt >>= 1; kk++; } q.kosu = kk; }
                    break;
                }
            }
            if (q.pos < 0 || pop32(q.gec & dmask) < HK_DT) continue;   /* dizinin başına vardı ya da isabeti düştü: bırak */
            HP[k++] = q;
        }
        HNA = k;
        for (int r = 1; r < k; r++) if (HP[r].puan > HP[r - 1].puan) { Isr t = HP[r]; HP[r] = HP[r - 1]; HP[r - 1] = t; }
        if (i < 48) continue;
        for (int s = 0; s < NS; s++) if (pfv[s]) {                 /* ileri aday: x[i] <-> y[pf + 1] */
            const int64_t e1 = (int64_t)pfv[s] + 1;
            if (e1 >= 31 && e1 < (int64_t)i) {
                const uint32_t g = cevir32(esit32(simdiki, hk_pakk(e1 - 31)));
                if (pop32(g) >= HK_VT) hk_isr_kur(e1 + 1, 1, g);
            }
        }
        if (HK_RC) {
            const uint64_t simdiki_c = cevir_grup(simdiki);
            for (int s = 0; s < NS; s++) if (prv[s]) {             /* ters-tümleyen aday: x[i - t] <-> 3 - y[b0 + t] */
                const int64_t b0 = (int64_t)prv[s] - HW - 2;
                if (b0 >= 1) {
                    const uint32_t g = esit32(simdiki_c, ~hk_pakk_o(b0, (int64_t)i));
                    if (pop32(g) >= HK_VT) hk_isr_kur(b0 - 1, -1, g);
                }
            }
        }
        if (kvar) {                                                /* bir önceki adımın tohumları: kovayı oku, yeni konumu başa yaz */
            uint32_t *bk = &HIDX[kprev * NSu];
            for (int s = 0; s < NS; s++) pfv[s] = bk[s];
            for (int s = NS - 1; s > 0; s--) bk[s] = bk[s - 1];
            bk[0] = (uint32_t)i;
            if (HK_RC) { const uint32_t *br = &HIDX[rprev * NSu]; for (int s = 0; s < NS; s++) prv[s] = br[s]; }
            for (int s = 0; s < NS; s++) {
                if (pfv[s]) ONAL(&HW2[((uint64_t)pfv[s] - 30) >> 5]);
                if (prv[s] > (uint32_t)HW + 2) ONAL(&HW2[((uint64_t)prv[s] - (uint64_t)HW - 2) >> 5]);
            }
        }
        if (hsp) {                         /* aralıklı tohum (hk_calis'teki gibi) */
            const uint64_t kf = knvar ? kn | (uint64_t)sym : hsp_topla(H);
            const uint64_t kr = knvar ? rn | ((uint64_t)(3 - sym) << (2 * (HK_RK - 1))) : hsp_topla(rcw >> (64 - 2 * HW));
            kn = hsp_topla(H << 2); rn = hsp_topla((rcw >> 2) >> (64 - 2 * HW)); knvar = 1;
            kprev = dogrudan ? kf : hsh(kf, HK_RK) >> (64 - HK_IB);
            rprev = dogrudan ? kr : hsh(kr, HK_RK) >> (64 - HK_IB);
        } else {
            kprev = dogrudan ? (H & KMASK) : hsh(H & KMASK, HK_RK) >> (64 - HK_IB);
            rprev = dogrudan ? rck : hsh(rck, HK_RK) >> (64 - HK_IB);
        }
        kvar = 1;
        ONAL(&HIDX[kprev * NSu]); if (HK_RC) ONAL(&HIDX[rprev * NSu]);
        if (dogrudan && hsp) {
            ONAL(&HIDX[kn * NSu]);
            if (HK_RC) for (uint64_t s2 = 0; s2 < 4; s2++) ONAL(&HIDX[(rn | ((3 - s2) << (2 * (HK_RK - 1)))) * NSu]);
        } else if (dogrudan) {
            ONAL(&HIDX[((H << 2) & KMASK) * NSu]);
            if (HK_RC) for (uint64_t s2 = 0; s2 < 4; s2++) ONAL(&HIDX[((rck >> 2) | ((3 - s2) << (2 * (HK_RK - 1)))) * NSu]);
        }
    }
    if (!mode) { hk_bosalt(&K); x1 = K.x1; x2 = K.x2; OB = NULL; kod_bitir(); }
    if (!SESSIZ && isatty(2)) fprintf(stderr, "\n");
    const int hata = K.hata;
    free(K.b);
    return !hata;
}
static int hk_calis_g(int mode, uint64_t *seq, uint64_t n) {
    const int ek3 = HK3_EK, ek3k = HK3_EK | HKE_KOD;             /* seviye 3'ün iki ayarı (kodon modeli kapalı / açık) özel kodla */
    if (HK_S == HK3_S && HK_EK == ek3) return hk_calis_gx(mode, seq, n, HK3_S, HK3_EK);
    if (HK_S == HK3_S && HK_EK == ek3k) return hk_calis_gx(mode, seq, n, HK3_S, HK3_EK | HKE_KOD);
    return hk_calis_gx(mode, seq, n, HK_S, HK_EK);
}

/* ==================== metin modeli ====================
 * Küçük akışlar (başlık satırları, satır düzeni, istisnalar, büyük/küçük harf maskesi) ve ham kip için bayt düzeyinde
 * bağlam karıştırma: 0, 1, 2, 3, 4, 6 bayt bağlamları, tamsayı karıştırıcı (bitin bayt içindeki önekiyle seçilir) + SSE. */
#define MTO 6
static const int MTORD[MTO] = {0, 1, 2, 3, 4, 6};
#define MTN 30                                  /* sayaç sınırı: metin daha çabuk uyum ister */
#define MLR 251658                              /* karıştırıcı öğrenme hızı 0,015, Q24 */
typedef struct {
    int bit;
    uint16_t *p[MTO]; uint8_t *n[MTO];
    int32_t w[256][MTO + 1];
    int32_t apm[256][AB];
    uint32_t hk[MTO], idx[MTO];
    uint64_t gecmis;
    int c0;
} Metin;
static Metin *metin_yeni(uint64_t ham) {          /* tablo boyu ham uzunluktan türetilir: açıcı aynısını kurar */
    Metin *m = (Metin *)calloc(1, sizeof *m);
    if (!m) { fprintf(stderr, "out of memory\n"); exit(1); }
    m->bit = 10;
    while (m->bit < 22 && ((uint64_t)1 << m->bit) < ham * 2) m->bit++;
    for (int k = 0; k < MTO; k++) {
        size_t s = (size_t)1 << m->bit;
        m->p[k] = (uint16_t *)malloc(s * sizeof(uint16_t)); m->n[k] = (uint8_t *)calloc(s, 1);
        if (!m->p[k] || !m->n[k]) { fprintf(stderr, "out of memory\n"); exit(1); }
        for (size_t i = 0; i < s; i++) m->p[k][i] = 32768;
    }
    for (int c = 0; c < 256; c++) for (int j = 0; j <= MTO; j++) m->w[c][j] = 1 << 22;   /* 0,25 */
    for (int j = 0; j < AB; j++) { int32_t v = sq((j - 16) * 128) << 8; for (int c = 0; c < 256; c++) m->apm[c][j] = v; }
    m->c0 = 1;
    return m;
}
static void metin_sil(Metin *m) { for (int k = 0; k < MTO; k++) { free(m->p[k]); free(m->n[k]); } free(m); }
/* bir bit: tahmin et, kodla ya da çöz, öğren */
static int metin_bit(Metin *m, int y, int coz) {
    int32_t st[MTO + 1];
    const int c0 = m->c0;
    for (int k = 0; k < MTO; k++) {
        m->idx[k] = k == 0 ? (uint32_t)c0 : ((m->hk[k] ^ ((uint32_t)c0 * 0x2545F491u)) * 0x9E3779B1u) >> (32 - m->bit);
        st[k] = ST16[m->p[k][m->idx[k]] >> 4];
    }
    st[MTO] = 64;
    int32_t dot = dot_q8(m->w[c0], st, MTO + 1), pm = sq(dot);
    int32_t u = (dot > 2047 ? 2047 : dot < -2047 ? -2047 : dot) + 2048, j1 = u >> 7, w1 = u & 127;
    int64_t a = ((int64_t)m->apm[c0][j1] * (128 - w1) + (int64_t)m->apm[c0][j1 + 1] * w1) >> 7;
    int32_t pr = (int32_t)((((int64_t)pm << 8) + 3 * a) / 4 + 128) >> 8;
    int p16 = pr < 16 ? 16 : pr > 65520 ? 65520 : pr;
    if (coz) y = dec(p16); else enc(y, p16);
    const int64_t RA = 1311, Y = (int64_t)y << 24;
    m->apm[c0][j1] += (int32_t)rsh64((Y - m->apm[c0][j1]) * (128 - w1) * RA, 23);
    m->apm[c0][j1 + 1] += (int32_t)rsh64((Y - m->apm[c0][j1 + 1]) * w1 * RA, 23);
    train(m->w[c0], st, MTO + 1, (y << 16) - pm, MLR);
    for (int k = 0; k < MTO; k++) {
        uint16_t *p = &m->p[k][m->idx[k]]; uint8_t *n = &m->n[k][m->idx[k]];
        int v = *p;
        v += (int)asr64((int64_t)((y ? 65535 : 0) - v) * RT[*n], 16);
        *p = (uint16_t)(v < 32 ? 32 : v > 65503 ? 65503 : v);
        if (*n < MTN) (*n)++;
    }
    m->c0 = c0 * 2 + y;
    if (m->c0 >= 256) {                             /* bayt bitti: bağlam karmalarını yenile */
        m->gecmis = (m->gecmis << 8) | (uint64_t)(m->c0 & 255);
        for (int k = 1; k < MTO; k++) {
            uint64_t c = MTORD[k] >= 8 ? m->gecmis : m->gecmis & (((uint64_t)1 << (8 * MTORD[k])) - 1);
            m->hk[k] = (uint32_t)(hsh(c, 200 + MTORD[k]) >> 32);
        }
        m->c0 = 1;
    }
    return y;
}
static void metin_kodla(Metin *m, int c) { for (int j = 7; j >= 0; j--) metin_bit(m, (c >> j) & 1, 0); }
static int metin_coz(Metin *m) { int c = 0; for (int j = 0; j < 8; j++) c = (c << 1) | metin_bit(m, 0, 1); return c; }
static void akis_sikistir(const Tampon *ham, Tampon *sik) {   /* tampon -> tampon */
    if (!ham->n) return;
    Metin *m = metin_yeni(ham->n);
    OB = sik; kod_bas();
    for (size_t i = 0; i < ham->n; i++) metin_kodla(m, ham->b[i]);
    kod_bitir(); OB = NULL;
    metin_sil(m);
}
static int akis_ac(const uint8_t *sik, size_t sn, uint64_t hn, Tampon *ham) {   /* 0: hata */
    if (!hn) return 1;
    if (hn > ((uint64_t)1 << 40)) return 0;
    Metin *m = metin_yeni(hn);
    IB = sik; IL = sn; IP = 0; ac_bas();
    for (uint64_t i = 0; i < hn; i++) tb_bayt(ham, metin_coz(m));
    IB = NULL;
    metin_sil(m);
    return 1;
}

/* ==================== FASTA kapsayıcısı ====================
 * Girdi satırlara '\n' ile bölünür ('\n'den hemen önceki '\r' satır sonuna aittir). '>' ile başlayan satırlar metin satırıdır
 * (içerikleri "başlıklar" akışına). Diğer satırlar dizi satırıdır; baytları "kalıntı"dır:
 *   ACGT / acgt -> DNA akışı (2 bit) + harf maskesi (büyük/küçük koşuları, yalnız ACGT üzerinde)
 *   başka her bayt (N, n, IUPAC, '-', boşluk, ...) -> istisna koşuları: (önceki koşudan boşluk, bayt, uzunluk)
 * Satır düzeni: her blok (metin satırları arasındaki dizi satırları) satır uzunluklarının koşu uzunluğu kodlaması.
 * Satır sonları: ilk satırın türü (LF/CRLF) temel; farklı olan satırların sırası listelenir. Her bayt geri gelir. */
enum { AK_METIN, AK_DUZEN, AK_IST, AK_MASKE, AKN };
typedef struct {
    Tampon ak[AKN];
    uint64_t T, R, n, istsay, satir, oz;
    int son_nl, cr0;
} Ayr;
static const char *AKAD[AKN] = {"headers", "layout", "exceptions", "mask"};

typedef struct {                                   /* ayrıştırıcı durumu */
    Ayr *a; uint64_t *seq;
    Tampon blok, dev, govde;
    uint64_t bloksay, run_uz, run_say, satir_uz, son_dev, devsay, mrun, ist_bas, ist_uz, ist_son;
    int satir_bas, tur, bek_cr, cr0_belli, kucuk, ist_acik, ist_b;
} Ays;
static uint8_t KLUT[256];
static void ays_ist_bitir(Ays *s) {
    if (!s->ist_acik) return;
    tb_vu(&s->a->ak[AK_IST], s->ist_bas - s->ist_son); tb_bayt(&s->a->ak[AK_IST], s->ist_b); tb_vu(&s->a->ak[AK_IST], s->ist_uz - 1);
    s->ist_son = s->ist_bas + s->ist_uz; s->ist_acik = 0; s->a->istsay++;
}
static inline void ays_kalinti(Ays *s, int c) {
    Ayr *a = s->a;
    uint8_t v = KLUT[c];
    if (v < 8) {
        int kc = v >> 2;
        if (kc != s->kucuk) { tb_vu(&a->ak[AK_MASKE], s->mrun); s->mrun = 0; s->kucuk = kc; }
        s->mrun++;
        DZ_KOY(s->seq, a->n, v & 3); a->n++;
    } else {
        if (s->ist_acik && c == s->ist_b && a->R == s->ist_bas + s->ist_uz) s->ist_uz++;
        else { ays_ist_bitir(s); s->ist_acik = 1; s->ist_b = c; s->ist_bas = a->R; s->ist_uz = 1; }
    }
    a->R++;
}
static void ays_run_bitir(Ays *s) {
    if (!s->run_say) return;
    tb_vu(&s->blok, s->run_uz); tb_vu(&s->blok, s->run_say - 1); s->bloksay++; s->run_say = 0;
}
static void ays_blok_bitir(Ays *s) {
    ays_run_bitir(s);
    tb_vu(&s->govde, s->bloksay); tb_ekle(&s->govde, s->blok.b, s->blok.n);
    s->blok.n = 0; s->bloksay = 0;
}
static void ays_satir_bitir(Ays *s, int cr) {
    if (s->satir_bas) s->tur = 0;                 /* boş satır: uzunluğu 0 olan dizi satırı */
    if (!s->cr0_belli) { s->a->cr0 = cr; s->cr0_belli = 1; }
    else if (cr != s->a->cr0) { tb_vu(&s->dev, s->a->satir - s->son_dev); s->son_dev = s->a->satir; s->devsay++; }
    if (s->tur) { tb_bayt(&s->a->ak[AK_METIN], '\n'); s->a->T++; ays_blok_bitir(s); }
    else if (s->run_say && s->satir_uz == s->run_uz) s->run_say++;
    else { ays_run_bitir(s); s->run_uz = s->satir_uz; s->run_say = 1; }
    s->a->satir++; s->satir_bas = 1; s->satir_uz = 0;
}
static inline void ays_icerik(Ays *s, int c) {
    if (s->satir_bas) { s->satir_bas = 0; s->tur = c == '>'; if (s->tur) return; }
    if (s->tur) tb_bayt(&s->a->ak[AK_METIN], c);
    else { ays_kalinti(s, c); s->satir_uz++; }
}
static int ayristir(FILE *f, Ayr *a, uint64_t *seq) {   /* 0: okuma hatası */
    memset(KLUT, 255, sizeof KLUT);
    for (int i = 0; i < 4; i++) { KLUT[(uint8_t)BS[i]] = (uint8_t)i; KLUT[(uint8_t)(BS[i] + 32)] = (uint8_t)(4 + i); }
    Ays s; memset(&s, 0, sizeof s); s.a = a; s.seq = seq; s.satir_bas = 1;
    uint64_t oz = 0xcbf29ce484222325ULL;
    enum { BL = 1 << 20 }; unsigned char *buf = (unsigned char *)malloc(BL); size_t r;
    if (!buf) { fprintf(stderr, "out of memory\n"); exit(1); }
    while ((r = fread(buf, 1, BL, f)) > 0) {
        for (size_t j = 0; j < r; j++) {
            int c = buf[j];
            oz = (oz ^ (uint64_t)c) * 0x100000001b3ULL;
            if (s.bek_cr) { s.bek_cr = 0; if (c == '\n') { ays_satir_bitir(&s, 1); continue; } ays_icerik(&s, '\r'); }
            if (c == '\r') { s.bek_cr = 1; continue; }
            if (c == '\n') { ays_satir_bitir(&s, 0); continue; }
            ays_icerik(&s, c);
        }
    }
    int hata = ferror(f);
    free(buf);
    if (s.bek_cr) ays_icerik(&s, '\r');
    if (!s.satir_bas) { a->son_nl = 0; ays_satir_bitir(&s, s.cr0_belli ? a->cr0 : 0); } else a->son_nl = 1;
    ays_blok_bitir(&s); ays_ist_bitir(&s);
    Tampon *d = &a->ak[AK_DUZEN];                  /* düzen = T, bloklar, satır sonu sapmaları */
    tb_vu(d, a->T); tb_ekle(d, s.govde.b, s.govde.n); tb_vu(d, s.devsay); tb_ekle(d, s.dev.b, s.dev.n);
    tb_bosalt(&s.govde); tb_bosalt(&s.blok); tb_bosalt(&s.dev);
    a->oz = oz;
    return !hata;
}

/* ---- geri kurma: akışlardan özgün baytlar (tamponlu yazıcı, yazarken özet) ---- */
typedef struct { FILE *f; uint8_t *b; size_t n; uint64_t oz, top; int hata; } Yazici;
static inline void y_bayt(Yazici *y, int c) {
    y->b[y->n++] = (uint8_t)c; y->oz = (y->oz ^ (uint64_t)(uint8_t)c) * 0x100000001b3ULL; y->top++;
    if (y->n == (1 << 20)) { if (fwrite(y->b, 1, y->n, y->f) != y->n) y->hata = 1; y->n = 0; }
}
static void y_bitir(Yazici *y) { if (y->n && fwrite(y->b, 1, y->n, y->f) != y->n) y->hata = 1; y->n = 0; }
typedef struct {                                   /* kalıntı kaynağı: istisna koşuları + DNA + maske */
    const uint64_t *seq; uint64_t n, bi, r;
    Okur ist; uint64_t ibas, iuz; int ib, ivar;
    Okur mas; uint64_t mkal; int kucuk;
    int hata;
} Kaynak;
static void kay_ist_sonraki(Kaynak *k) {
    if (k->ist.i >= k->ist.n) { k->ivar = 0; return; }
    uint64_t bosluk = ok_vu(&k->ist); k->ib = ok_bayt(&k->ist); uint64_t uz = ok_vu(&k->ist);
    if (k->ist.hata || uz >= ((uint64_t)1 << 62) || bosluk >= ((uint64_t)1 << 62)) { k->hata = 1; k->ivar = 0; return; }
    k->ibas = (k->ivar ? k->ibas + k->iuz : 0) + bosluk; k->iuz = uz + 1; k->ivar = 1;
    if (KLUT[k->ib] < 8) k->hata = 1;             /* istisna ACGT olamaz */
}
static void kay_mas_sonraki(Kaynak *k) {
    k->kucuk ^= 1;
    k->mkal = k->mas.i < k->mas.n ? ok_vu(&k->mas) : UINT64_MAX;
}
static void kalinti_yaz(Kaynak *k, Yazici *y, uint64_t say) {
    while (say && !k->hata) {
        if (k->ivar && k->r == k->ibas) {          /* istisna koşusu */
            uint64_t m = k->iuz < say ? k->iuz : say;
            for (uint64_t t = 0; t < m; t++) y_bayt(y, k->ib);
            k->r += m; say -= m; k->ibas += m; k->iuz -= m;
            if (!k->iuz) kay_ist_sonraki(k);
            continue;
        }
        if (k->ivar && k->ibas < k->r) { k->hata = 1; return; }
        uint64_t m = say;
        if (k->ivar && k->ibas - k->r < m) m = k->ibas - k->r;
        for (uint64_t t = 0; t < m; t++) {
            if (k->bi >= k->n) { k->hata = 1; return; }
            while (!k->mkal) kay_mas_sonraki(k);
            k->mkal--;
            y_bayt(y, BS[DZ(k->seq, k->bi)] + (k->kucuk ? 32 : 0)); k->bi++;
        }
        k->r += m; say -= m;
    }
}
static int geri_kur(const Ayr *a, const uint64_t *seq, Yazici *y) {   /* 0: akışlar tutarsız (bozuk dosya) */
    memset(KLUT, 255, sizeof KLUT);
    for (int i = 0; i < 4; i++) { KLUT[(uint8_t)BS[i]] = (uint8_t)i; KLUT[(uint8_t)(BS[i] + 32)] = (uint8_t)(4 + i); }
    Okur d = {a->ak[AK_DUZEN].b, a->ak[AK_DUZEN].n, 0, 0};
    uint64_t TS = ok_vu(&d), satir = 0;
    if (d.hata || TS > a->ak[AK_METIN].n) return 0;
    size_t govde = d.i;
    for (uint64_t b = 0; b <= TS && !d.hata; b++) {   /* ön tarama: satır sayısı (son satırı bilmek için) */
        uint64_t nr = ok_vu(&d);
        for (uint64_t j = 0; j < nr && !d.hata; j++) {
            ok_vu(&d); uint64_t say = ok_vu(&d) + 1;
            if (say > ((uint64_t)1 << 40) || satir + say > ((uint64_t)1 << 41)) return 0;
            satir += say;
        }
        if (nr > d.n) return 0;
    }
    satir += TS;
    uint64_t devsay = ok_vu(&d);
    if (d.hata || devsay > satir) return 0;
    Okur dev = {d.b, d.n, d.i, 0};
    uint64_t dev_sonraki = devsay ? ok_vu(&dev) : UINT64_MAX, devkal = devsay;
    Kaynak k; memset(&k, 0, sizeof k);
    k.seq = seq; k.n = a->n;
    k.ist = (Okur){a->ak[AK_IST].b, a->ak[AK_IST].n, 0, 0}; kay_ist_sonraki(&k);
    k.mas = (Okur){a->ak[AK_MASKE].b, a->ak[AK_MASKE].n, 0, 0}; k.kucuk = 1; kay_mas_sonraki(&k);
    Okur mt = {a->ak[AK_METIN].b, a->ak[AK_METIN].n, 0, 0};
    d.i = govde;
    uint64_t si = 0;                               /* satır sırası */
    #define SATIR_SONU() do { \
        int cr = a->cr0; \
        if (si == dev_sonraki) { cr ^= 1; if (--devkal) { uint64_t dd = ok_vu(&dev); if (!dd) return 0; dev_sonraki += dd; } else dev_sonraki = UINT64_MAX; } \
        if (si + 1 < satir || a->son_nl) { if (cr) y_bayt(y, '\r'); y_bayt(y, '\n'); } \
        si++; } while (0)
    for (uint64_t b = 0; b <= TS; b++) {
        if (b > 0) {                               /* metin satırı */
            y_bayt(y, '>');
            for (;;) { int c = ok_bayt(&mt); if (mt.hata) return 0; if (c == '\n') break; y_bayt(y, c); }
            SATIR_SONU();
        }
        uint64_t nr = ok_vu(&d);
        for (uint64_t j = 0; j < nr; j++) {
            uint64_t uz = ok_vu(&d), say = ok_vu(&d) + 1;
            if (d.hata) return 0;
            for (uint64_t t = 0; t < say; t++) { kalinti_yaz(&k, y, uz); if (k.hata) return 0; SATIR_SONU(); }
        }
    }
    #undef SATIR_SONU
    if (d.hata || dev.hata || devkal || si != satir) return 0;
    if (mt.i != mt.n || k.bi != k.n || k.ivar || k.ist.hata || k.mas.hata || k.mas.i != k.mas.n || k.hata) return 0;
    return 1;
}

/* ==================== dosya biçimi VSC7 (küçük-endian, değişken uzunluklu alanlar; ayrıntı: src/FORMAT.md) ====================
 * "VSC7" | u8 biçim (3: 2 bit DNA akışı, 4: hızlı çekirdek, 6: ana model ile metin ve sakla kipleri; başka değer geçersiz)
 *        | u8 kip (0: FASTA/DNA, 1: ham, 2: sakla) | vu dosya boyu | u64 dosyanın FNV-1a 64 özeti
 * kip 1: ardından dosyanın tamamı metin modeliyle, dosya sonuna kadar. kip 2: dosyanın kendisi (sıkışmayan veri).
 * kip 0: u8 bayrak (b0 son satır sonu var, b1 temel satır sonu CRLF, b2 model ayarları varsayılan, b3 2 bit DNA akışı,
 *                   b4 hızlı çekirdek, b5 düzeltici ağ açık (yalnız b2 = 1 iken)) | vu baz sayısı n
 *        b4 = 1 (seviye 1, 2; biçim 4): b2 = b3 = 0. n > 0 ise: u8 kimlik (1, 2: o seviyenin varsayılanı, tablo boyları n'den;
 *                   0: açık alanlar: u8 model sayısı, model başına u8 derece, u8 karma tablo biti, işaretçi sayısı, tohum k,
 *                   dizin biti, doğrulama eşiği, düşürme penceresi, düşürme eşiği, u8 (ters-tümleyen | düzeltme tablosu << 1 |
 *                   ağaç << 2), u8 sayaç sınırı, u16 (büyük-endian) olasılık kırpması, u8 karıştırıcı kayması, u8 isabet
 *                   tablosu kayması); 3: seviye 2'nin varsayılanı + tohum deseni; 4: açık alanlar + tohum deseni (desen: u8 açıklık,
 *                   u32 maske, küçük uçlu; d. bit = şimdiki baza uzaklığı d olan baz anahtarda; 1 sayısı = tohum k).
 *                   Ardından 4 akış (aşağıdaki gibi, metin modeliyle) ve hızlı çekirdeğin DNA akışı.
 *        b3 = 1 (seviye 0; biçim 3): model alanları yok; 4 akış ham saklanır (sıkışık boy = ham boy); DNA akışı ceil(n/4)
 *                   bayt, her baytta 4 baz, ilk baz en üst iki bitte (A=0 C=1 G=2 T=3), son bayttaki boş bitler 0.
 *        ana model (biçim 6), n > 0 ise: u8 HBH K2B MTB R1B; b2 = 0 ise ardından: ağaç türü, ağaç sırası, ir, model bayrakları
 *                   (rm sse indel nn repl), K2 K2S MX NLIM NH RK S11 PA4 PB4 (u8), vu RMAX, 8 x zz RG RBETA RLIM IND_T
 *                   LWINIT LR LR2 NLR, u8 YER, vu OZ, 5 x u8 YR, u8 HAR HAR2 GCR, 9 x vu HAE[3] HAE2[3] GCE[3].
 *                   b2 = 1: en iyi oran seviyesinin ayarı (aşağıdaki varsayılanlar, OZ = OZ_TUM), düzeltici ağ b5'ten.
 *        ana model + doğrulamalı aday (biçim 7), n > 0: biçim 6'nın alanları, iki ekle: (1) R1B'den hemen sonra tohum deseni: u8 SPW
 *                   (0: bitişik tohum); SPW > 0 ise u32 SPM (küçük uçlu; d. bit = şimdiki baza uzaklığı d olan baz anahtarda);
 *                   (2) b2 = 0 ise alanların sonunda u8 DGVT DGNT DGM0, zz DGGAM DGLMAX; b2 = 1 ise eşik dizi boyundan (dg_kural),
 *                   ötekiler varsayılan.
 *        4 akış (başlıklar, düzen, istisnalar, maske): vu ham boy; ham boy > 0 ise vu sıkışık boy
 *        akışların verisi sırayla; ardından DNA akışı dosya sonuna kadar. */
#define VAR_AGAC "cift:ATCG"
static int varsayilan_mi(const char *agac, int ir, int rm) {
    return !strcmp(agac, VAR_AGAC) && ir == 1 && rm == 1 && USE_SSE == 1 && USE_INDEL == 1 && NN == 1 && REPL == 1 &&
           K2 == 20 && K2S == 1 && MX == 3 && NLIM == 255 && NH == 32 && RK == 12 && S11 == 16 && PA4 == 6 && PB4 == 2 &&
           RMAX == 64 && RG == 58982 && RBETA == 58982 && RLIM == (9 << 16) && IND_T == (1 << 16) && LWINIT == -435412 &&
           LR == 67109 && LR2 == 33554 && NLR == 201327;
}
static void yeni_ayar(void) {                                    /* rejim alanlarının varsayılanı (b2 = 1 iken açıcı kullanır) */
    static const int yr[NYE] = {4, 6, 4, 4, 5};
    static const int he[3] = {9830, 19660, 26214}, ge[3] = {21627, 27525, 34079};
    YER = 2; OZ = OZ_TUM; HAR = 6; HAR2 = 3; GCR = 5;
    for (int k = 0; k < NYE; k++) YR[k] = yr[k];
    for (int k = 0; k < 3; k++) { HAE[k] = HAE2[k] = he[k]; GCE[k] = ge[k]; }
}
static int yeni_varsayilan(void) {
    return YER == 2 && OZ == OZ_TUM && YR[0] == 4 && YR[1] == 6 && YR[2] == 4 && YR[3] == 4 && YR[4] == 5 && HAR == 6 && HAR2 == 3 && GCR == 5 &&
           HAE[0] == 9830 && HAE[1] == 19660 && HAE[2] == 26214 && HAE2[0] == 9830 && HAE2[1] == 19660 && HAE2[2] == 26214 &&
           GCE[0] == 21627 && GCE[1] == 27525 && GCE[2] == 34079;
}
/* Doğrulamalı adayın eşiği dizi boyuna bağlıdır (aday gürültüsü, 12-mer başına düşen konum sayısıyla artar): ölçüm (-5):
 * 5-8 M bazda eşik 16 en iyi (20: +%0,06…+%0,12), 38 M'de 19-20, 139 M bazda ve bütün genomda 20. 2^20 bazdan kısa dizide
 * kazanç yok (±birkaç bayt): seviyeler orada doğrulamayı kapatır (biçim 6, 0.16 ile aynı dosya). Biçim 7'de b2 = 1 iken
 * açıcı eşiği bu kuraldan, öteki alanları aşağıdaki varsayılandan alır. */
#define DG_ALT_N ((uint64_t)1 << 20)
static int dg_kural(uint64_t n) { return n < ((uint64_t)1 << 24) ? 16 : n < ((uint64_t)1 << 25) ? 18 : 20; }
static void dg_ayar(int vt) { DGVT = vt; DGNT = 2; DGM0 = 20; DGGAM = 19660; DGLMAX = -65536; }
static int dg_varsayilan(uint64_t n) { return DGVT == dg_kural(n) && DGNT == 2 && DGM0 == 20 && DGGAM == 19660 && DGLMAX == -65536; }
/* Aralıklı tohumun deseni (ağırlık 12): ölçüm (-5, eşik kuraldan; bitişik tohuma göre): genel desen insan/fare/kivi 5-8 M bazda
 * -%0,19…-%0,40, chr21 (38 M) -%0,41, 139 M baz insan -%0,38; kodon deseni (her üç bazdan ikisi: kodonun üçüncü, en değişken konumunu
 * atlar) üç bakteride -%0,23…-%0,40 (genel desen orada -%0,14…-%0,19; kodon deseni ökaryotta -%0,07…-%0,19). Seçim dizinin kodon
 * dönemselliğinden: 3 baz arayla eşitlik, 2 ve 4 baz arayla eşitliğin ortalamasından sıksa kodon deseni. Seçilen desen başlığa yazılır. */
#define SP_GENEL_W 16
#define SP_GENEL_M 0xF66Fu                         /* 1111011001101111 (soldaki en eski baz) */
#define SP_KODON_W 17
#define SP_KODON_M 0x1B6DBu                        /* 11011011011011011 */
static int SP_OTO = 0;                             /* seviye varsayılanı: desen dizinin kodon dönemselliğinden (DNACM_SP verilirse 0) */
static int kodon_donemli(const uint64_t *seq, uint64_t n) {
    uint64_t c[5] = {0, 0, 0, 0, 0};
    for (uint64_t i = 0; i + 36 <= n; i += 32) {      /* i..i+31 ile i+d..i+d+31 (d = 2, 3, 4): eşit baz sayısı */
        const uint64_t a = seq[i >> 5], a1 = seq[(i >> 5) + 1];
        for (int d = 2; d <= 4; d++) {
            uint64_t x = a ^ ((a >> (2 * d)) | (a1 << (64 - 2 * d)));
            x = (x | x >> 1) & 0x5555555555555555ull;
            c[d] += (uint64_t)(32 - pop32((uint32_t)x) - pop32((uint32_t)(x >> 32)));
        }
    }
    return 2 * c[3] > c[2] + c[4];
}
#define HSP_GENEL_W 19
#define HSP_GENEL_M 0x74CAFu                       /* hızlı çekirdeğin genel deseni: 1110100110010101111 (tek yuvalı dizinde daha açık desen iyi) */
#define HSP_ALT_N ((uint64_t)1 << 20)              /* bundan kısa dizide -2 değişmez (kimlik 2; 0.16 ile aynı dosya) */
static int HSP_OTO = 0;                            /* -2'de aralıklı tohum KAPALI (bütün genomda -%0,80, ama sıkıştırma süresi +%25;
                                                      değerlendirme için duruyor). 1 yapılırsa desen kodon dönemselliğinden. DNACM_HSP ile denenir. */
static void hsp_ortam(void) {                      /* DNACM_HSP = "0" (bitişik) ya da desen (soldaki en eski baz) */
    const char *p = getenv("DNACM_HSP");
    if (!p) return;
    const size_t w = strlen(p);
    HSP_OTO = 0; HSPW = 0; HSPM = 0;
    if (!strcmp(p, "0")) return;
    if (w < 8 || w > 32) { HSPW = 255; return; }   /* geçersiz: hk_gecerli reddeder */
    HSPW = (int)w;
    for (size_t j = 0; j < w; j++) { if (p[j] == '1') HSPM |= (uint32_t)1 << (w - 1 - j); else if (p[j] != '0') HSPW = 255; }
}
static int DG_KURAL = 0, DG_ALT = 0;              /* seviye varsayılanı: eşik dizi boyundan / kısa dizide kapalı (DNACM_DGVT verilirse ikisi de 0) */
static uint64_t zz(int32_t v) { return v >= 0 ? (uint64_t)v << 1 : (((uint64_t)(-(int64_t)v)) << 1) - 1; }
static int32_t zzc(uint64_t u) { return (u & 1) ? (int32_t)(-(int64_t)(u >> 1) - 1) : (int32_t)(u >> 1); }
static void p64t(Tampon *t, uint64_t v) { for (int i = 0; i < 8; i++) tb_bayt(t, (int)(v >> (8 * i)) & 255); }
static uint64_t g64o(Okur *o) { uint64_t v = 0; for (int i = 0; i < 8; i++) v |= (uint64_t)ok_bayt(o) << (8 * i); return v; }

static int ayar_gecerli(void) {                   /* hem sıkıştırırken hem açarken aynı denetim */
    return (K2 == 0 || (K2 >= 12 && K2 <= 24)) && sp_gecerli() && DGVT >= 0 && DGVT <= 32 && DGNT >= 0 && DGNT <= 8 && DGM0 >= 0 && DGM0 <= 32 &&
           DGGAM >= 0 && DGGAM <= (4 << 16) && DGLMAX >= LMIN && DGLMAX <= 0 && HBH >= 12 && HBH <= 34 && K2B >= 10 && K2B <= 32 && MTB >= 10 && MTB <= 32 &&
           K2S >= 1 && K2S <= 255 && MX >= 1 && MX <= NMX && NLIM >= 1 && NLIM <= 255 && NH >= 1 && NH <= NHM &&
           RK >= 8 && RK <= 31 && R1B >= 16 && R1B <= 32 && S11 >= 1 && S11 <= 255 && RMAX >= 1 && RMAX <= RCAP &&
           PA4 >= 1 && PA4 <= 255 && PB4 >= 1 && PB4 <= 255 && RG >= 0 && RG <= 65536 && RBETA >= 0 && RBETA <= 65536 &&
           RLIM > 0 && RLIM <= (64 << 16) && IND_T >= 0 && IND_T <= (64 << 16) && LWINIT >= LMIN && LWINIT <= 0 &&
           LR >= 0 && LR <= (1 << 24) && LR2 >= 0 && LR2 <= (1 << 24) && NLR >= 0 && NLR <= (1 << 24) &&
           USE_SSE >= 0 && USE_SSE <= 1 && USE_INDEL >= 0 && USE_INDEL <= 1 && NN >= 0 && NN <= 1 && REPL >= 0 && REPL <= 1 &&
           (YER == 1 || YER == 2) && OZ >= 0 && OZ <= OZ_TUM && HAR >= 1 && HAR <= 15 && HAR2 >= 1 && HAR2 <= 15 && GCR >= 1 && GCR <= 15 &&
           YR[0] >= 0 && YR[0] <= 15 && YR[1] >= 0 && YR[1] <= 15 && YR[2] >= 0 && YR[2] <= 15 && YR[3] >= 0 && YR[3] <= 15 && YR[4] >= 0 && YR[4] <= 15 &&
           HAE[0] >= 0 && HAE[0] <= HAE[1] && HAE[1] <= HAE[2] && HAE[2] <= 65536 &&
           HAE2[0] >= 0 && HAE2[0] <= HAE2[1] && HAE2[1] <= HAE2[2] && HAE2[2] <= 65536 &&
           GCE[0] >= 0 && GCE[0] <= GCE[1] && GCE[1] <= GCE[2] && GCE[2] <= 65536;
}

static int R1B_ELLE = 0, TAVAN = 22, R1TAVAN = 22;
static int RK_TEMEL = 12, R1B_TEMEL = 22;         /* seviye + ortam değişkenlerinden sonraki tohum ayarı (boyut_sec her çağrıda buradan başlar) */
/* -M verilmeyince: dizi boyuna göre, en çok TAVAN bit. Çok büyük dizide (OTO_N bazdan çok) bu tablolar dolar (T2T'de seviye 3, seviye 2'den
 * yalnız %0,11 küçüktü): orada bütçe kendiliğinden dizinin kendi belleği + baz başına 0,75 bayt tablo olur (genomda ~6,2 GB), en az
 * dizi boyuna göre seçilecek boylar (ve 22 bit) kadar. Dizinin bellekte nasıl tutulduğu (dizi_bayt) değişse de tablo payı aynı kalır.
 * En iyi oran seviyesinde (0.18'de 6; 0.16-0.17'de 5) bütçe baz başına OTO_BUYUK/1000 bayttır: T2T'de 13,70 GB → H=26 K=28 T=27, yani bütün genomda ölçülüp
 * açılarak doğrulanan düzen (-M 13700000000 ile aynı plan, aynı dosya; gerçek bellek ~10,5 GiB). Bütün genomda bellek bu seviyeye %0,74
 * kazandırıyor (bütçesiz 546.494.519 → 542.468.480 bayt); daha büyük bütçe (16G → H=27 K=27 T=28) daha kötüydü: dağılım toplamdan önemli. */
#define OTO_N (1ULL << 28)
#define OTO_BUYUK 4395                             /* en iyi oran seviyesi, n > OTO_N: bütçe = n × 4,395 bayt */
#define NSEV 6                                     /* seviye 0…5 (açıklama: seviye_uygula) */
#define SEV_HIZLI 3                                /* 1…SEV_HIZLI: hızlı çekirdek (3: güçlü çekirdek) */
static int SEVIYE;
#define BUYUK_DIZIN_N ((uint64_t)1 << 31)
static void boyut_sec(uint64_t n, int rm, uint64_t B, int elle) {   /* tablo boyları: açık verilmediyse dizi boyuna ya da bütçeye göre */
    RK = RK_TEMEL; R1B = R1B_TEMEL;
    if (!elle && !B) {                             /* dizi boyuna göre (küçük dosyada az bellek) */
        int lg = 0; while (lg < 40 && ((uint64_t)1 << lg) < n) lg++;
        int v = lg + 2 < 16 ? 16 : lg + 2 > TAVAN ? TAVAN : lg + 2;
        HBH = K2B = MTB = v; if (!R1B_ELLE) R1B = v < R1TAVAN ? v : R1TAVAN;
        if (n > OTO_N) {
            uint64_t oto = SEVIYE >= NSEV - 1 ? n / 1000 * OTO_BUYUK + n % 1000 * OTO_BUYUK / 1000 : dizi_bayt(n) + EK_BAYT + n / 4 * 3;
            if (SEVIYE >= NSEV - 1 && rm && RK == 12 && !R1B_ELLE && R1B < 24 && n >= BUYUK_DIZIN_N) {   /* en iyi oran seviyesi, insan boyunda dizi: 12 bazlık tohum
                                       DOĞRUDAN dizinde (2^24 kova); bütçe dizinin büyümesi kadar artar, öteki tablolar aynı kalır (T2T: H26 K28
                                       T27, bellek +0,75 GiB). Ölçüm (T2T, doğrulamalı aday + aralıklı tohumla; karma dizine göre): ilk 492 M
                                       bazda -%0,23. Eşik ölçülen boyda: 2^28-2^31 bazda kazanç ölçülmedi, bellek orada görece çok artardı. */
                oto += ((uint64_t)S11 * 4 << 24) - ((uint64_t)S11 * 4 << R1B);
                R1B = 24;
            }
            uint64_t taban = plan_bayt(n, rm, HBH, K2B, MTB, R1B);                /* en az: dizi boyuna göre seçilecek boylar */
            const uint64_t t22 = plan_bayt(n, rm, 22, 22, 22, R1B);              /* butce() 22 bitten başlar */
            if (t22 > taban) taban = t22;
            B = oto > taban ? oto : taban;
        }
    }
    if (B && !elle) butce(n, rm, B);
}

static uint64_t boyut_coz(const char *s) {      /* "13.7G", "14000M", "512K", "123456789" (K/M/G/T = 1024 tabanlı) */
    char *e; double v = strtod(s, &e);
    switch (*e) { case 't': case 'T': v *= 1024; /* fallthrough */
                  case 'g': case 'G': v *= 1024; /* fallthrough */
                  case 'm': case 'M': v *= 1024; /* fallthrough */
                  case 'k': case 'K': v *= 1024; break; default: break; }
    if (!(v > 0) || v > 1e18) { fprintf(stderr, "invalid size: %s\n", s); exit(1); }
    return (uint64_t)v;
}
/* ayar ortam değişkenleri: yalnız sıkıştırırken okunur, sabit noktaya çevrilip dosyaya yazılır */
static void ortam_i(const char *k, int *v) { const char *s = getenv(k); if (s) *v = atoi(s); }
static void ortam_q(const char *k, int32_t *v, double olcek) {
    const char *s = getenv(k); if (!s) return;
    double d = atof(s) * olcek; *v = (int32_t)(d < 0 ? d - 0.5 : d + 0.5);
}
static int IR_ELLE = 0;
static int SEVIYE = 2, IR_SEV = -1;
/* En üst seviye (0.15'in -7'si; 0.16'da kapalı, yeni tasarımı bekliyor): süreye bakmaz. Dizinin ilk SINIR_BAZ bazını (dizi kısaysa tamamını) her ayar adayıyla sıkıştırır ve en küçük
 * çıktıyı veren adayla devam eder: önce ilk üç aday, sonra kazananın ters-tamamlayıcı öğrenmesi kapalı hâli. Adaylar büyük ayarı
 * ve -5'in ayarını içerdiği için, deneme bütün diziyi kapsadığında sınır seviyesinin çıktısı o ikisinden büyük olamaz. Dosya biçimi aynıdır (seçilen
 * ayar başlığa yazılır); açma süresi seçilen ayarınki kadardır. */
static int SINIR = 0;
#define SINIR_BAZ ((uint64_t)64 << 20)
typedef struct { const char *ad; int rmax, s11, tavan, nn; } Aday;
#define NADAY 3
static const Aday ADAY[NADAY] = {
    {"128 pointers + correction network", 128, 32, 24, 1},      /* büyük ayar (0.14'ün -8'i) */
    {"128 pointers", 128, 32, 24, 0},
    {"64 pointers", 64, 16, 22, 0},                        /* -5'in ayarı */
};
static void aday_uygula(int c) { RMAX = ADAY[c].rmax; S11 = ADAY[c].s11; TAVAN = ADAY[c].tavan; NN = ADAY[c].nn; }
static int IKIBIT = 0;                                    /* seviye 0: desen aramadan 2 bit paketleme */
/* Seviyeler (0.18): 0 = 2 bit; 1 ve 2 = hızlı çekirdek (2 varsayılan); 3 = güçlü hızlı çekirdek (0.18'de eklendi: 2 ile ana model
 * arasındaki süre basamağını doldurur); 4 = ana model, 32 işaretçi (0.20: 2^28 bazdan uzun dizide 64 işaretçi + 16 yuva, sev4_buyuk);
 * 5 = en iyi oran (64 işaretçi; büyük dizide büyük tablo düzeni,
 * insan boyunda doğrudan tohum dizini). Ana modelin bütün seviyelerinde düzeltme tablosu, kodon modeli, doğrulamalı aday ve aralıklı
 * tohum (0.17) açık. SEV_AYAR: ana model seviyesinin ayar numarası.
 * 0.17'den 0.18'e: eski 3 (ana modelin hafif ayarı: K2 0, MX 2, SSE kapalı, ir 0, RMAX 16, S11 8, tablolar en çok 20 bit, doğrulama
 * eşiği 20) kaldırıldı: insan boyunda yeni 3 ondan hem küçük hem birkaç kat hızlı. Yeri yeni 3'ün; 4 ve 5 aynı (dosyalar aynı).
 * Eski 3'ün dosyaları açılır (ayarlar başlıkta). 0.15'ten 0.16'ya: eski 4 kaldırıldı, eski 5 → 4, eski 6 → 5. Eski 7 (sınır: ayar
 * adaylarını dener) kapalı: kodu (SINIR, ADAY) duruyor, yeni tasarımı gelince yeniden açılacak. 0.14'ten 0.15'e: eski 4 → 3, 5 → 4,
 * 6 → 5, 7 → 6. */
static const int SEV_AYAR[NSEV] = {0, 0, 0, 0, 6, 7};
/* seviye: yalnız model ayarlarını seçer (dosya biçimi aynı; ayarlar başlığa yazılır) */
static void seviye_uygula(int yeni_sv, int *rm) {
    (void)rm;
    if (yeni_sv == 0) { IKIBIT = 1; return; }
    if (yeni_sv >= 1 && yeni_sv <= SEV_HIZLI) { HIZLI = 1; return; }   /* hızlı çekirdek: ayarları dizi boyu belli olunca hk_hazir() verir */
    const int sv = SEV_AYAR[yeni_sv];
    if (sv <= 7) NN = 0;                                  /* düzeltici ağ yalnız büyük ayarda (katkısı ortalamada ~0, süresi +%25) */
    switch (sv) {
    case 5: RMAX = 16; S11 = 8; K2 = 0; break;
    case 6: RMAX = 32; S11 = 8; break;
    case 9: RMAX = 128; S11 = 32; TAVAN = 24; break;     /* daha çok işaretçi, büyük tablolar (~2,3 GB) */
    default: break;
    }
    OZ |= OZ_XCM | OZ_KOD;                                /* düzeltme tablosu ve kodon modeli */
    dg_ayar(20); DG_ALT = 1; DG_KURAL = 1; SP_OTO = 1;               /* doğrulamalı aday: ana modelin bütün seviyelerinde; eşik dizi boyundan */
}
static void ortam_l(const char *ad, int *v, int n) {             /* "a,b,c": virgülle ayrılmış n tamsayı (eksik kalanlar değişmez) */
    const char *s = getenv(ad);
    for (int k = 0; s && *s && k < n; k++) { char *e; long x = strtol(s, &e, 10); if (e == s) break; v[k] = (int)x; s = *e == ',' ? e + 1 : e; }
}
static void ortam_oku(int *rm) {
    ortam_i("DNACM_RM", rm); ortam_i("DNACM_SSE", &USE_SSE); ortam_i("DNACM_INDEL", &USE_INDEL); ortam_i("DNACM_K2", &K2);
    ortam_i("DNACM_RMAX", &RMAX); ortam_i("DNACM_MX", &MX); ortam_i("DNACM_NLIM", &NLIM); ortam_i("DNACM_NN", &NN);
    ortam_i("DNACM_NH", &NH); ortam_i("DNACM_RK", &RK); ortam_i("DNACM_S11", &S11); ortam_i("DNACM_REPL", &REPL);
    ortam_i("DNACM_YER", &YER); ortam_i("DNACM_OZ", &OZ); ortam_i("DNACM_HAR", &HAR); ortam_i("DNACM_HAR2", &HAR2); ortam_i("DNACM_GCR", &GCR);
    ortam_l("DNACM_YR", YR, NYE); ortam_l("DNACM_HAE", HAE, 3); ortam_l("DNACM_HAE2", HAE2, 3); ortam_l("DNACM_GCE", GCE, 3);
    if (getenv("DNACM_R1B")) { ortam_i("DNACM_R1B", &R1B); R1B_ELLE = 1; }
    ortam_q("DNACM_RG", &RG, 65536); ortam_q("DNACM_RBETA", &RBETA, 65536); ortam_q("DNACM_RLIM", &RLIM, 65536);
    ortam_q("DNACM_IND_T", &IND_T, 65536); ortam_q("DNACM_LR", &LR, 16777216); ortam_q("DNACM_LR2", &LR2, 16777216);
    ortam_q("DNACM_NLR", &NLR, 16777216);
    if (getenv("DNACM_DGVT")) { ortam_i("DNACM_DGVT", &DGVT); DG_KURAL = DG_ALT = 0; }
    {   const char *p = getenv("DNACM_SP");        /* "0": bitişik tohum; desen: "1111011001101111" (soldaki en eski baz); RK = 1 sayısı */
        if (p) {
            const size_t w = strlen(p);
            SP_OTO = 0; SPW = 0; SPM = 0;
            if (strcmp(p, "0")) {
                if (w < 8 || w > 32) SPW = 255;        /* geçersiz: ayar_gecerli reddeder */
                else {
                    int c = 0;
                    SPW = (int)w;
                    for (size_t j = 0; j < w; j++) { if (p[j] == '1') { SPM |= (uint32_t)1 << (w - 1 - j); c++; } else if (p[j] != '0') SPW = 255; }
                    RK = c;
                }
            }
        }
    }
    ortam_i("DNACM_DGNT", &DGNT); ortam_i("DNACM_DGM0", &DGM0);
    ortam_i("DNACM_DGGAMQ", &DGGAM); ortam_i("DNACM_DGLMAXQ", &DGLMAX);      /* Q16 tamsayı */
    int32_t pa = PA4, pb = PB4; ortam_q("DNACM_PA", &pa, 4); ortam_q("DNACM_PB", &pb, 4); PA4 = pa; PB4 = pb;
    const char *s = getenv("DNACM_WINIT");
    if (s) {                                      /* log2(WINIT), Q16; tamsayı log2 ile */
        double w = atof(s);
        if (!(w > 0 && w <= 1)) { fprintf(stderr, "DNACM_WINIT must be in 0..1\n"); exit(1); }
        LWINIT = lg2((uint64_t)(w * 1073741824.0 + 0.5)) - (30 << 16);
    }
}

static void kullanim(int kod) {                  /* kod 0: --help (stdout); 1: yanlış kullanım (stderr) */
    fprintf(kod ? stderr : stdout,
        "VisionC " SURUM " - lossless DNA compressor\n"
        "  compress  : visionc c [-0..-5] [-M budget] [-H n -K n -T n] [-S n] [-a pair:ATCG] [-i 0|1] [-q] input output.vc\n"
        "  decompress: visionc d [-q] output.vc restored\n"
        "  input: FASTA (multi-record, lowercase, N/IUPAC, CRLF) or a plain sequence; every byte comes back as it was.\n"
        "         Files that are not DNA (protein, text, RNA written with U) go through a general text model.\n"
        "  -0..-5  speed/ratio level (default -2): -0 2 bits per base without pattern search (disk speed; N, mask, headers kept),\n"
        "          -1 fast core, context models only; -2 default: fast core + repeat pointers,\n"
        "          -3 strong fast core (more repeat candidates, a second mixer, probability refinement; codon model in coding\n"
        "          sequence), -4 main model, -5 best ratio\n"
        "  -M  memory budget (e.g. 13.7G, 14000M, or bytes; G and M are binary units); table sizes are chosen to fit it.\n"
        "      Without it they follow the sequence length (whole human genome: -2 0.8 GiB, -4 2.9 GiB, -5 10.5 GiB)\n"
        "  -H/-K/-T  bits of the context tables / k=20 index / match table (default: by sequence length)\n"
        "  -S  write every n-th position to the k=20 index (default 1)\n"
        "  -q  quiet: a single RESULT line\n"
        "  --help, --version\n");
    exit(kod);
}

static int gecici_bitir(const char *gec, const char *cik) {   /* geçici dosyayı hedefin yerine koy */
#ifdef _WIN32
    remove(cik);
#endif
    if (rename(gec, cik)) { fprintf(stderr, "cannot rename to: %s\n", cik); remove(gec); return 0; }
    return 1;
}

/* başlığın model kısmı. model_turu: "varsayılan" bayrağı (b2; -7'nin ayarı, ağ hariç) ve ağ biti (b5).
 * model_alan_yaz: varsayılan olmayan ayarın alanları (sıra ve içerik biçim tanımıdır). */
static void model_turu(const char *agac, int ir, int rm, uint64_t n, int *vars, int *ag) {
    *vars = *ag = 0;
    if (!n) return;
    const int nn0 = NN; NN = 1;
    *vars = varsayilan_mi(agac, ir, rm) && yeni_varsayilan() && (!DGVT || dg_varsayilan(n));
    NN = nn0; *ag = *vars && NN;
}
static void model_alan_yaz(Tampon *h, const char *agac, int ir, int rm) {
    const char *q = strchr(agac, ':');
    tb_bayt(h, agac[0] == 'z' ? 'z' : 'c');
    tb_bayt(h, (code(q[1]) << 6) | (code(q[2]) << 4) | (code(q[3]) << 2) | code(q[4]));
    tb_bayt(h, ir); tb_bayt(h, rm | USE_SSE << 1 | USE_INDEL << 2 | NN << 3 | REPL << 4);
    int u[9] = {K2, K2S, MX, NLIM, NH, RK, S11, PA4, PB4};
    for (int i = 0; i < 9; i++) tb_bayt(h, u[i]);
    tb_vu(h, (uint64_t)RMAX);
    int32_t q8[8] = {RG, RBETA, RLIM, IND_T, LWINIT, LR, LR2, NLR};
    for (int i = 0; i < 8; i++) tb_vu(h, zz(q8[i]));
    tb_bayt(h, YER); tb_vu(h, (uint64_t)OZ);
    for (int i = 0; i < NYE; i++) tb_bayt(h, YR[i]);
    tb_bayt(h, HAR); tb_bayt(h, HAR2); tb_bayt(h, GCR);
    for (int i = 0; i < 3; i++) tb_vu(h, (uint64_t)HAE[i]);
    for (int i = 0; i < 3; i++) tb_vu(h, (uint64_t)HAE2[i]);
    for (int i = 0; i < 3; i++) tb_vu(h, (uint64_t)GCE[i]);
    if (DGVT) { tb_bayt(h, DGVT); tb_bayt(h, DGNT); tb_bayt(h, DGM0); tb_vu(h, zz(DGGAM)); tb_vu(h, zz(DGLMAX)); }   /* biçim 7 */
}

/* Seviye 4, büyük dizi (0.20): OTO_N bazdan uzun dizide 64 işaretçi + 16 yuva (seviye 5'in işaretçi ayarı; tablo bütçesi seviye 4'ün
 * kuralıyla aynı kalır). Ölçüm (T2T, bütün genom): 541.699.580 → 538.445.646 bayt (-%0,60), tepe bellek +64 MB; tek başına 64 işaretçi
 * -%0,21, tek başına 16 yuva -%0,34. Kısa dizide 32 işaretçi + 8 yuva kalır (16 veride 64/16'nın kazancı ortanca %0,09, 16 yuvanınki ~0;
 * süre +%27): oradaki dosyalar değişmez. DNACM_RMAX ya da DNACM_S11 verilmişse kural uygulanmaz (eski ayar: ikisi 32 ve 8). Ayar başlığa
 * yazıldığı için açıcı ve dosya biçimi aynıdır. */
static void sev4_buyuk(uint64_t n) {
    if (SEVIYE == NSEV - 2 && !HIZLI && !IKIBIT && n > OTO_N && !getenv("DNACM_RMAX") && !getenv("DNACM_S11")) { RMAX = 64; S11 = 16; }
}
static int sikistir(const char *gir, const char *cik, const char *agac, int ir, uint64_t B, int elle) {
    int rm = 1;
    if (!build_tree(agac)) { fprintf(stderr, "invalid symbol tree (e.g. pair:ATCG, chain:TACG)\n"); return 1; }
    if (ir != 0 && ir != 1) { fprintf(stderr, "-i must be 0 or 1\n"); return 1; }
    seviye_uygula(SEVIYE, &rm);
    if (IR_SEV >= 0 && ir == 1 && !IR_ELLE) ir = IR_SEV;
    ortam_oku(&rm);
    if (rm != 0 && rm != 1) { fprintf(stderr, "DNACM_RM must be 0 or 1\n"); return 1; }
    if (!ayar_gecerli()) { fprintf(stderr, "invalid setting (table size or DNACM_* variable)\n"); return 1; }   /* bellek ayırmadan önce */
    RK_TEMEL = RK; R1B_TEMEL = R1B;
    if (getenv("DNACM_PLAN_N") && !HIZLI && !IKIBIT) {     /* geliştirme: verilen baz sayısı (ve -M) için seçilecek boyutlar (dosya okunmaz) */
        const uint64_t pn = strtoull(getenv("DNACM_PLAN_N"), NULL, 10);
        sev4_buyuk(pn);
        boyut_sec(pn, rm, B, elle);
        fprintf(stderr, "plan: n=%llu budget=%.2f GB -> H=%d K=%d T=%d R=%d, seed k=%d x %d slots | %.2f GB\n", (unsigned long long)pn, B / 1e9,
                HBH, K2B, MTB, R1B, RK, S11, plan_bayt(pn, rm, HBH, K2B, MTB, R1B) / 1e9);
        return 0;
    }
    FILE *f = fopen(gir, "rb"); if (!f) { fprintf(stderr, "cannot open: %s\n", gir); return 1; }
    if (fseeko(f, 0, SEEK_END)) { fprintf(stderr, "read error\n"); return 1; }
    int64_t fl = (int64_t)ftello(f); rewind(f);
    if (fl < 0) { fprintf(stderr, "read error\n"); return 1; }
    uint64_t boy = (uint64_t)fl;
    if (fl == INT64_MAX) { fprintf(stderr, "not a regular file: %s\n", gir); return 1; }      /* klasör (Linux) */
    if (boy >= 0xFFFFFFF0ULL) { fprintf(stderr, "file too large (at most ~4.29 GB)\n"); return 1; }
    uint64_t *seq = (uint64_t *)buyuk(DZ_BAYT(boy));
    Ayr a; memset(&a, 0, sizeof a);
    if (!ayristir(f, &a, seq)) { fprintf(stderr, "read error\n"); return 1; }
    int kip = boy && (a.n < boy / 4 || a.istsay > a.n / 16 + 64);   /* DNA değil: ham kip */
    Tampon h; memset(&h, 0, sizeof h);
    tb_ekle(&h, (const uint8_t *)"VSC7", 4); tb_bayt(&h, 6); tb_bayt(&h, kip); tb_vu(&h, boy); p64t(&h, a.oz);
    fo = fopen(cik, "wb"); if (!fo) { fprintf(stderr, "cannot write: %s\n", cik); return 1; }
    setvbuf(fo, NULL, _IOFBF, 1 << 20);
    uint64_t n = a.n;
    if (kip) {                                     /* ham: dosyanın tamamı metin modeliyle */
        for (int k = 0; k < AKN; k++) tb_bosalt(&a.ak[k]);
        free(seq); seq = NULL; n = 0;
        fwrite(h.b, 1, h.n, fo);
        rewind(f);
        if (!IKIBIT) {                             /* seviye 0: metin modeli yok, aşağıda olduğu gibi saklanır */
            Metin *m = metin_yeni(boy);
            OB = NULL; kod_bas();
            enum { BL = 1 << 20 }; unsigned char *buf = (unsigned char *)malloc(BL); size_t r;
            if (!buf) { fprintf(stderr, "out of memory\n"); return 1; }
            while ((r = fread(buf, 1, BL, f)) > 0) for (size_t j = 0; j < r; j++) metin_kodla(m, buf[j]);
            free(buf); kod_bitir(); metin_sil(m);
        }
    } else if (IKIBIT) {                           /* seviye 0: 2 bit DNA, akışlar ham */
        h.b[4] = 3;                                /* biçim 3: 2 bit DNA akışı */
        tb_bayt(&h, a.son_nl | a.cr0 << 1 | 8); tb_vu(&h, n);
        for (int k = 0; k < AKN; k++) { tb_vu(&h, a.ak[k].n); if (a.ak[k].n) tb_vu(&h, a.ak[k].n); }
        fwrite(h.b, 1, h.n, fo);
        for (int k = 0; k < AKN; k++) { if (a.ak[k].n) fwrite(a.ak[k].b, 1, a.ak[k].n, fo); tb_bosalt(&a.ak[k]); }
        enum { PB = 1 << 20 }; uint8_t *pb = (uint8_t *)malloc(PB);
        if (!pb) { fprintf(stderr, "out of memory\n"); return 1; }
        for (uint64_t i = 0; i < n;) {             /* 4 baz -> 1 bayt, ilk baz en üst bitlerde */
            size_t m = 0;
            for (; m < PB && i + 4 <= n; m++, i += 4)
                pb[m] = (uint8_t)(DZ(seq, i) << 6 | DZ(seq, i + 1) << 4 | DZ(seq, i + 2) << 2 | DZ(seq, i + 3));
            if (m < PB && i < n) {                 /* son, eksik bayt: boş bitler 0 */
                uint8_t x = 0; int j = 0;
                for (; i < n; i++, j++) x |= (uint8_t)(DZ(seq, i) << (6 - 2 * j));
                pb[m++] = x;
            }
            fwrite(pb, 1, m, fo);
        }
        free(pb);
    } else if (HIZLI && n) {                       /* seviye 1, 2: hızlı çekirdek; yan akışlar metin modeliyle (baz yoksa: alttaki genel yol, biçim 6) */
        hk_hazir(SEVIYE, n);
        const int kimlik = hk_ortam() ? 0 : SEVIYE;
        hsp_ortam();
        if (HK_GUCLU && SEVIYE == SEV_HIZLI) {     /* seviye 3: desen ve kodon modeli dizinin kodon dönemselliğinden (ikisi de başlığa yazılır) */
            const int kd = n >= HSP_ALT_N ? kodon_donemli(seq, n) : 1;
            if (!getenv("DNACM_HSP") && n >= HSP_ALT_N) { HSPW = kd ? SP_KODON_W : HSP_GENEL_W; HSPM = kd ? SP_KODON_M : HSP_GENEL_M; }
            if (!getenv("DNACM_HEK") && (kd || n < HK3_KOD_N)) HK_EK |= HKE_KOD;   /* kodlayan dizi ya da kısa dizi (süre önemsiz): kodon modeli */
        }
        if (HSP_OTO && kimlik == 2 && n >= HSP_ALT_N) {     /* seviye 2: aralıklı tohum, desen dizinin kodon dönemselliğinden (başlığa yazılır) */
            const int kd = kodon_donemli(seq, n);
            HSPW = kd ? SP_KODON_W : HSP_GENEL_W; HSPM = kd ? SP_KODON_M : HSP_GENEL_M;
        }
        const uint64_t plan = hk_gecerli(n) ? hk_plan(n) : 0;
        if (!plan || (B && plan > B)) {
            if (!plan) fprintf(stderr, "invalid setting (DNACM_H* variable; table bits are limited by the sequence length)\n");
            else fprintf(stderr, "budget too small: at least %.2f GB needed\n", plan / 1e9);
            fclose(f); fclose(fo); remove(cik); temizle(seq); tb_bosalt(&h); for (int k = 0; k < AKN; k++) tb_bosalt(&a.ak[k]);
            return 1;
        }
        h.b[4] = 4;                                /* biçim 4: hızlı çekirdek */
        tb_bayt(&h, a.son_nl | a.cr0 << 1 | 16); tb_vu(&h, n);
        hk_baslik_yaz(&h, kimlik);
        Tampon sik[AKN]; memset(sik, 0, sizeof sik);
        for (int k = 0; k < AKN; k++) {
            akis_sikistir(&a.ak[k], &sik[k]);
            tb_vu(&h, a.ak[k].n); if (a.ak[k].n) tb_vu(&h, sik[k].n);
            if (!SESSIZ && a.ak[k].n) fprintf(stderr, "  stream %-10s %10llu -> %8llu bytes\n", AKAD[k], (unsigned long long)a.ak[k].n, (unsigned long long)sik[k].n);
        }
        fwrite(h.b, 1, h.n, fo);
        for (int k = 0; k < AKN; k++) { if (sik[k].n) fwrite(sik[k].b, 1, sik[k].n, fo); tb_bosalt(&sik[k]); tb_bosalt(&a.ak[k]); }
        if (!SESSIZ) {
            char ad[96]; hk_ad(ad, sizeof ad);
            fprintf(stderr, "VisionC %s | %llu bytes, %llu bases | fast core: %s | plan %.2f GB\n", SURUM,
                    (unsigned long long)boy, (unsigned long long)n, ad, plan / 1e9);
        }
        HK_ZBAS();
        hk_kur(n);
        HK_ZBIT("tables");
        if (!(HK_GUCLU ? hk_calis_g(0, seq, n) : hk_calis(0, seq, n))) { fprintf(stderr, "write error\n"); return 1; }
        HK_ZBIT("core");
        hk_temizle();
    } else {
        Tampon enk; memset(&enk, 0, sizeof enk); int enk_var = 0;   /* sınır seviyesi: kazanan denemenin akışı (bütün diziyi kapsadıysa) */
        if (SINIR && n) {
            const uint64_t nd = n < SINIR_BAZ ? n : SINIR_BAZ;
            const int ses0 = SESSIZ, ir0 = ir;
            int eni = -1, enir = ir; uint64_t enb = 0;
            for (int c = 0; c < NADAY + 1; c++) {      /* son tur: kazanan aday, ters-tamamlayıcı öğrenme kapalı */
                if (c == NADAY && (IR_ELLE || !ir0)) break;
                aday_uygula(c < NADAY ? c : eni);
                const int ird = c < NADAY ? ir0 : 0;
                boyut_sec(nd, rm, B, elle);
                if (!ayar_gecerli()) continue;
                Tampon t; memset(&t, 0, sizeof t);
                SESSIZ = 1; init(rm); OB = &t; kod_bas(); run(0, seq, nd, ird, rm); kod_bitir(); OB = NULL; tablo_birak(); SESSIZ = ses0;
                uint64_t top = t.n;                     /* karşılaştırılan boy: akış + başlıktaki ayar alanları (küçük dosyada belirleyici) */
                { int vars_, ag_; Tampon al; memset(&al, 0, sizeof al);
                  model_turu(agac, ird, rm, n, &vars_, &ag_);
                  if (!vars_) { model_alan_yaz(&al, agac, ird, rm); top += al.n; }
                  tb_bosalt(&al); }
                if (!SESSIZ) fprintf(stderr, "  trial %d/%d: %-28s%-6s %10llu bytes (%llu bases)\n", c + 1, NADAY + 1, ADAY[c < NADAY ? c : eni].ad,
                                     ird ? "" : ", -i 0", (unsigned long long)top, (unsigned long long)nd);
                if (eni < 0 || top < enb) { if (c < NADAY) eni = c; enir = ird; enb = top; Tampon g = enk; enk = t; t = g; }
                tb_bosalt(&t);
            }
            if (eni < 0) { fprintf(stderr, "invalid setting (table size or DNACM_* variable)\n"); tb_bosalt(&enk); eni = 0; }
            aday_uygula(eni); ir = enir;
            enk_var = nd == n && enk.n > 0;
            if (!enk_var) tb_bosalt(&enk);
        }
        sev4_buyuk(n);
        if (DG_ALT && n < DG_ALT_N) DGVT = 0; else if (DG_KURAL) DGVT = dg_kural(n);
        if (!DGVT || (SP_OTO && RK != 12)) { SPW = 0; SPM = 0; }                  /* aralıklı tohum yalnız doğrulamalı adayla (biçim 7); doğrulama kapalıysa
                                                                                     DNACM_SP deseninden yalnız RK kalır (bitişik tohum, biçim 6) */
        else if (SP_OTO) { const int kd = kodon_donemli(seq, n); SPW = kd ? SP_KODON_W : SP_GENEL_W; SPM = kd ? SP_KODON_M : SP_GENEL_M; }
        boyut_sec(n, rm, B, elle);
        if (!ayar_gecerli()) {
            fprintf(stderr, "invalid setting (table size or DNACM_* variable)\n");
            fclose(f); fclose(fo); remove(cik); temizle(seq); tb_bosalt(&h); tb_bosalt(&enk); for (int k = 0; k < AKN; k++) tb_bosalt(&a.ak[k]);
            return 1;
        }
        int vars, ag;
        model_turu(agac, ir, rm, n, &vars, &ag);
        if (n && DGVT) h.b[4] = 7;                 /* biçim 7: ana model + doğrulamalı aday alanları */
        tb_bayt(&h, a.son_nl | a.cr0 << 1 | vars << 2 | ag << 5); tb_vu(&h, n);
        if (n) {
            tb_bayt(&h, HBH); tb_bayt(&h, K2B); tb_bayt(&h, MTB); tb_bayt(&h, R1B);
            if (h.b[4] == 7) {                     /* biçim 7: tohum deseni (u8 açıklık; 0 değilse u32 maske, küçük uçlu) */
                tb_bayt(&h, SPW);
                if (SPW) for (int k = 0; k < 4; k++) tb_bayt(&h, (int)(SPM >> (8 * k) & 255));
            }
            if (!vars) model_alan_yaz(&h, agac, ir, rm);
        }
        Tampon sik[AKN]; memset(sik, 0, sizeof sik);
        for (int k = 0; k < AKN; k++) {
            akis_sikistir(&a.ak[k], &sik[k]);
            tb_vu(&h, a.ak[k].n); if (a.ak[k].n) tb_vu(&h, sik[k].n);
            if (!SESSIZ && a.ak[k].n) fprintf(stderr, "  stream %-10s %10llu -> %8llu bytes\n", AKAD[k], (unsigned long long)a.ak[k].n, (unsigned long long)sik[k].n);
        }
        fwrite(h.b, 1, h.n, fo);
        for (int k = 0; k < AKN; k++) { if (sik[k].n) fwrite(sik[k].b, 1, sik[k].n, fo); tb_bosalt(&sik[k]); tb_bosalt(&a.ak[k]); }
        if (n) {
            uint64_t plan = plan_bayt(n, rm, HBH, K2B, MTB, R1B);
            if (B && plan > B) fprintf(stderr, "warning: the chosen sizes exceed the budget (%.2f GB > %.2f GB)\n", plan / 1e9, B / 1e9);
            if (!SESSIZ) {
                fprintf(stderr, "VisionC %s | %llu bytes, %llu bases | tables: H=%d K=%d T=%d R=%d S=%d, seed k=%d x %d slots | plan %.2f GB", SURUM,
                        (unsigned long long)boy, (unsigned long long)n, HBH, K2B, MTB, R1B, K2S, RK, S11, plan / 1e9);
                if (B) fprintf(stderr, " | budget %.2f GB", B / 1e9);
                fprintf(stderr, "\n");
            }
            if (enk_var) { fwrite(enk.b, 1, enk.n, fo); tb_bosalt(&enk); }   /* sınır seviyesi: kazanan deneme zaten bütün dizi */
            else {
                init(rm);
                OB = NULL; kod_bas();
                run(0, seq, n, ir, rm);
                kod_bitir();
            }
        }
    }
    if (fflush(fo) || ferror(fo)) { fprintf(stderr, "write error\n"); return 1; }
    int64_t szl = (int64_t)ftello(fo);
    if (fclose(fo) || szl < 0) { fprintf(stderr, "write error\n"); return 1; }
    if (kip == 1 && (IKIBIT || (uint64_t)szl > h.n + boy)) {   /* sıkışmadı (ya da seviye 0): olduğu gibi sakla (kip 2) */
        kip = 2; h.b[5] = 2;
        fo = fopen(cik, "wb"); if (!fo) { fprintf(stderr, "cannot write: %s\n", cik); return 1; }
        fwrite(h.b, 1, h.n, fo); rewind(f);
        enum { BL = 1 << 20 }; unsigned char *buf = (unsigned char *)malloc(BL); size_t r;
        if (!buf) { fprintf(stderr, "out of memory\n"); return 1; }
        while ((r = fread(buf, 1, BL, f)) > 0) fwrite(buf, 1, r, fo);
        free(buf);
        if (fflush(fo) || ferror(fo)) { fprintf(stderr, "write error\n"); return 1; }
        szl = (int64_t)ftello(fo);
        if (fclose(fo) || szl < 0) { fprintf(stderr, "write error\n"); return 1; }
    }
    fclose(f);
    tb_bosalt(&h);
    temizle(seq);
    double t = simdi() - T0; long kb = tepe_kb();
    printf("RESULT mode=c version=%s core=%s size=%llu bases=%llu bytes=%llu bpb=%.6f seconds=%.1f peak_MB=%.1f H=%d K=%d T=%d S=%d\n", SURUM,
           kip == 2 ? "store" : kip ? "text" : IKIBIT ? "2bit" : HIZLI && n ? "fast" : "main", (unsigned long long)boy, (unsigned long long)n, (unsigned long long)szl,
           n ? 8.0 * (double)szl / (double)n : 0.0, t, kb / 1024.0, HBH, K2B, MTB, K2S);
    return 0;
}

static int ac(const char *gir, const char *cik) {
    fi = fopen(gir, "rb"); if (!fi) { fprintf(stderr, "cannot open: %s\n", gir); return 1; }
    setvbuf(fi, NULL, _IOFBF, 1 << 20);
    if (fseeko(fi, 0, SEEK_END)) { fprintf(stderr, "read error\n"); return 1; }
    int64_t fsz = (int64_t)ftello(fi); rewind(fi);
    uint8_t hb[512]; size_t hn = fread(hb, 1, sizeof hb, fi);
    Okur o = {hb, hn, 0, 0};
    uint64_t boy = 0, oz = 0, n = 0; int kip = 0, bayrak = 0, ir = 1, rm = 1;
    char agac[16]; snprintf(agac, sizeof agac, "%s", VAR_AGAC);
    uint64_t ahn[AKN] = {0}, asn[AKN] = {0};
    int ikibit = 0, hizli = 0;
    int iyi = hn >= 6 && !memcmp(hb, "VSC7", 4) && hb[5] <= 2 && (hb[4] == 6 || (!hb[5] && (hb[4] == 3 || hb[4] == 4 || hb[4] == 7)));
    if (!iyi && hn >= 6 && !memcmp(hb, "VSC7", 4) && hb[4] <= 5) {
        fprintf(stderr, "this file was written by an early development version of VisionC (format %d); this version cannot open it\n", hb[4]);
        fclose(fi); return 1;
    }
    const int alt = iyi ? hb[4] : 0;
    if (iyi) {
        o.i = 6; kip = hb[5]; boy = ok_vu(&o); oz = g64o(&o);
        iyi = !o.hata && boy < 0xFFFFFFF0ULL;
    }
    if (iyi && !kip) {
        bayrak = ok_bayt(&o); n = ok_vu(&o);
        ikibit = bayrak >> 3 & 1; hizli = bayrak >> 4 & 1;
        iyi = !o.hata && n <= boy && (bayrak <= 31 || ((alt == 6 || alt == 7) && bayrak <= 63 && (bayrak & 4))) &&
              (hizli ? alt == 4 && !(bayrak & 12) : ikibit ? alt == 3 && !(bayrak & 4) : (alt == 6 || (alt == 7 && n)));
        if (iyi && n && hizli) iyi = hk_baslik_oku(&o, n);
        if (iyi && n && !ikibit && !hizli) {
            HBH = ok_bayt(&o); K2B = ok_bayt(&o); MTB = ok_bayt(&o); R1B = ok_bayt(&o);
            SPW = 0; SPM = 0;
            if (alt == 7) {                        /* tohum deseni */
                SPW = ok_bayt(&o);
                if (SPW) for (int k = 0; k < 4; k++) SPM |= (uint32_t)ok_bayt(&o) << (8 * k);
            }
            yeni_ayar();                            /* rejim alanlarının varsayılanı (b2 = 0 ise aşağıda okunur) */
            dg_ayar(alt == 7 ? dg_kural(n) : 0);     /* biçim 6: doğrulamalı aday yok; biçim 7: b2 = 1 ise varsayılanı (eşik dizi boyundan) */
            if (bayrak & 4) NN = bayrak >> 5 & 1;   /* varsayılan ayar: düzeltici ağ b5'te */
            else {
                int tur = ok_bayt(&o), sira = ok_bayt(&o);
                ir = ok_bayt(&o); int mb = ok_bayt(&o);
                snprintf(agac, sizeof agac, "%s:%c%c%c%c", tur == 'z' ? "zincir" : "cift", BS[(sira >> 6) & 3], BS[(sira >> 4) & 3], BS[(sira >> 2) & 3], BS[sira & 3]);
                rm = mb & 1; USE_SSE = mb >> 1 & 1; USE_INDEL = mb >> 2 & 1; NN = mb >> 3 & 1; REPL = mb >> 4 & 1;
                K2 = ok_bayt(&o); K2S = ok_bayt(&o); MX = ok_bayt(&o); NLIM = ok_bayt(&o); NH = ok_bayt(&o);
                RK = ok_bayt(&o); S11 = ok_bayt(&o); PA4 = ok_bayt(&o); PB4 = ok_bayt(&o);
                uint64_t rmx = ok_vu(&o); RMAX = rmx > RCAP ? RCAP + 1 : (int)rmx;
                int32_t *q8[8] = {&RG, &RBETA, &RLIM, &IND_T, &LWINIT, &LR, &LR2, &NLR};
                for (int i = 0; i < 8; i++) { uint64_t u = ok_vu(&o); *q8[i] = u > 0xFFFFFFFFull ? INT32_MIN : zzc(u); }
                YER = ok_bayt(&o); { uint64_t u = ok_vu(&o); OZ = u > OZ_TUM ? -1 : (int)u; }
                for (int i = 0; i < NYE; i++) YR[i] = ok_bayt(&o);
                HAR = ok_bayt(&o); HAR2 = ok_bayt(&o); GCR = ok_bayt(&o);
                int *e9[9] = {&HAE[0], &HAE[1], &HAE[2], &HAE2[0], &HAE2[1], &HAE2[2], &GCE[0], &GCE[1], &GCE[2]};
                for (int i = 0; i < 9; i++) { uint64_t u = ok_vu(&o); *e9[i] = u > 65536 ? -1 : (int)u; }
                if (alt == 7) {
                    DGVT = ok_bayt(&o); DGNT = ok_bayt(&o); DGM0 = ok_bayt(&o);
                    { uint64_t u = ok_vu(&o); DGGAM = u > 0xFFFFFFFFull ? INT32_MIN : zzc(u); }
                    { uint64_t u = ok_vu(&o); DGLMAX = u > 0xFFFFFFFFull ? INT32_MIN : zzc(u); }
                    if (!DGVT) o.hata = 1;         /* biçim 7 yalnız doğrulamalı aday açıkken yazılır */
                }
                iyi = (tur == 'z' || tur == 'c') && ir <= 1 && mb <= 31;
            }
            iyi = iyi && !o.hata && ayar_gecerli() && build_tree(agac);
        }
        for (int k = 0; k < AKN && iyi; k++) {
            ahn[k] = ok_vu(&o); asn[k] = ahn[k] ? ok_vu(&o) : 0;
            iyi = !o.hata && ahn[k] <= 4 * boy + 64 && asn[k] <= (uint64_t)fsz && (!ikibit || asn[k] == ahn[k]);
        }
    }
    if (!iyi || o.hata) { fprintf(stderr, "not a VisionC file, or damaged, or written by a newer version\n"); fclose(fi); return 1; }
    size_t gecici_uz = strlen(cik) + 8; char *gec = (char *)malloc(gecici_uz);
    if (!gec) { fprintf(stderr, "out of memory\n"); return 1; }
    snprintf(gec, gecici_uz, "%s.vctmp", cik);
    Yazici y; memset(&y, 0, sizeof y); y.oz = 0xcbf29ce484222325ULL;
    y.b = (uint8_t *)malloc(1 << 20);
    y.f = fopen(gec, "wb");
    if (!y.b || !y.f) { fprintf(stderr, "cannot write: %s\n", gec); return 1; }
    uint64_t *seq = NULL;
    int tamam = 1;
    if (kip == 2) {                                /* olduğu gibi saklanmış */
        if (fseeko(fi, (int64_t)o.i, SEEK_SET)) tamam = 0;
        for (uint64_t i = 0; i < boy && tamam; i++) { int c = getc(fi); if (c == EOF) tamam = 0; else y_bayt(&y, c); }
    } else if (kip) {
        if (fseeko(fi, (int64_t)o.i, SEEK_SET)) tamam = 0;
        if (tamam && boy) {
            Metin *m = metin_yeni(boy);
            IB = NULL; ac_bas();
            for (uint64_t i = 0; i < boy; i++) y_bayt(&y, metin_coz(m));
            metin_sil(m);
        }
    } else {
        Ayr a; memset(&a, 0, sizeof a);
        a.n = n; a.son_nl = bayrak & 1; a.cr0 = bayrak >> 1 & 1;
        if (fseeko(fi, (int64_t)o.i, SEEK_SET)) tamam = 0;
        for (int k = 0; k < AKN && tamam; k++) {
            if (!ahn[k]) continue;
            uint8_t *sb = (uint8_t *)malloc(asn[k] ? asn[k] : 1);
            if (!sb) { fprintf(stderr, "out of memory\n"); return 1; }
            if (fread(sb, 1, asn[k], fi) != asn[k]) tamam = 0;
            else if (ikibit) tb_ekle(&a.ak[k], sb, asn[k]);
            else if (!akis_ac(sb, asn[k], ahn[k], &a.ak[k])) tamam = 0;
            free(sb);
        }
        if (tamam && n && ikibit) {                /* 2 bit DNA akışı: dosyanın kalanı tam ceil(n/4) bayt olmalı */
            uint64_t pn = (n + 3) / 4;
            int64_t yer = (int64_t)ftello(fi);
            if (yer < 0 || (uint64_t)(fsz - yer) != pn) tamam = 0;
            enum { PB = 1 << 20 }; uint8_t *pb = tamam ? (uint8_t *)malloc(PB) : NULL;
            if (tamam && !pb) { fprintf(stderr, "out of memory\n"); return 1; }
            if (tamam) seq = (uint64_t *)buyuk(DZ_BAYT(n));
            for (uint64_t i = 0, kalan = pn; tamam && kalan;) {
                size_t m = kalan < PB ? (size_t)kalan : PB;
                if (fread(pb, 1, m, fi) != m) { tamam = 0; break; }
                for (size_t j = 0; j < m; j++, i += 4) {
                    const uint8_t x = pb[j];
                    if (i + 4 <= n) { DZ_KOY(seq, i, x >> 6); DZ_KOY(seq, i + 1, x >> 4 & 3); DZ_KOY(seq, i + 2, x >> 2 & 3); DZ_KOY(seq, i + 3, x & 3); }
                    else {                         /* son bayt: kullanılmayan bitler 0 olmalı */
                        for (uint64_t t = 0; t < 4; t++) {
                            const int v = x >> (6 - 2 * t) & 3;
                            if (i + t < n) DZ_KOY(seq, i + t, v); else if (v) tamam = 0;
                        }
                    }
                }
                kalan -= m;
            }
            free(pb);
        } else if (tamam && n && hizli) {
            if (!SESSIZ) {
                char ad[96]; hk_ad(ad, sizeof ad);
                fprintf(stderr, "VisionC %s | decompress | %llu bytes, %llu bases | fast core: %s | plan %.2f GB\n", SURUM,
                        (unsigned long long)boy, (unsigned long long)n, ad, hk_plan(n) / 1e9);
            }
            HK_ZBAS();
            seq = (uint64_t *)buyuk(DZ_BAYT(n));
            hk_kur(n);
            HK_ZBIT("tables");
            if (HK_GUCLU) hk_calis_g(1, seq, n); else hk_calis(1, seq, n);
            HK_ZBIT("core");
            hk_temizle();
        } else if (tamam && n) {
            if (!SESSIZ) fprintf(stderr, "VisionC %s | decompress | %llu bytes, %llu bases | H=%d K=%d T=%d R=%d S=%d | plan %.2f GB\n", SURUM,
                                 (unsigned long long)boy, (unsigned long long)n, HBH, K2B, MTB, R1B, K2S, plan_bayt(n, rm, HBH, K2B, MTB, R1B) / 1e9);
            seq = (uint64_t *)buyuk(DZ_BAYT(n));
            init(rm);
            IB = NULL; ac_bas();
            run(1, seq, n, ir, rm);
        }
        if (tamam) tamam = geri_kur(&a, seq, &y);
        for (int k = 0; k < AKN; k++) tb_bosalt(&a.ak[k]);
    }
    fclose(fi);
    y_bitir(&y);
    int yhata = y.hata | (fclose(y.f) != 0);
    free(y.b);
    temizle(seq);
    if (!tamam || yhata || y.top != boy || y.oz != oz) {
        remove(gec); free(gec);
        if (yhata) { fprintf(stderr, "write error\n"); return 1; }
        fprintf(stderr, "CHECKSUM ERROR: the file is damaged (its content does not match the stored checksum); no output written\n");
        return 2;
    }
    if (!gecici_bitir(gec, cik)) { free(gec); return 1; }
    free(gec);
    double t = simdi() - T0; long kb = tepe_kb();
    printf("RESULT mode=d version=%s core=%s size=%llu bases=%llu seconds=%.1f peak_MB=%.1f checksum=ok\n", SURUM, kip == 2 ? "store" : kip ? "text" : ikibit ? "2bit" : hizli ? "fast" : "main",
           (unsigned long long)boy, (unsigned long long)n, t, kb / 1024.0);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) kullanim(1);
    if (!strcmp(argv[1], "--help") || !strcmp(argv[1], "-h")) kullanim(0);
    if (!strcmp(argv[1], "--version")) { printf("VisionC " SURUM "\n"); return 0; }
    char mod = argv[1][0];
    const char *agac = VAR_AGAC; char agacb[24];
    int ir = 1, a = 2, elle = 0;
    uint64_t B = 0;
    while (a < argc && argv[a][0] == '-' && argv[a][1]) {
        char o = argv[a][1];
        if (o == 'q') { SESSIZ = 1; a++; continue; }
        if (o >= '0' && o <= '9' && !argv[a][2]) {
            SEVIYE = o - '0'; a++;
            if (SEVIYE >= NSEV) { fprintf(stderr, "the level must be 0..%d (best ratio: -%d)\n", NSEV - 1, NSEV - 1); exit(1); }
            continue;
        }
        if (a + 1 >= argc) kullanim(1);
        const char *v = argv[a + 1];
        switch (o) {
            case 'M': B = boyut_coz(v); break;
            case 'H': HBH = atoi(v); elle = 1; break;
            case 'K': K2B = atoi(v); elle = 1; break;
            case 'T': MTB = atoi(v); elle = 1; break;
            case 'S': K2S = atoi(v); break;
            case 'a':                                /* pair: / chain: = eski yazımla cift: / zincir: */
                if (!strncmp(v, "pair:", 5) || !strncmp(v, "chain:", 6)) {
                    snprintf(agacb, sizeof agacb, "%s%.8s", v[0] == 'p' ? "cift" : "zincir", strchr(v, ':')); agac = agacb;
                } else agac = v;
                break;
            case 'i': ir = atoi(v); IR_ELLE = 1; break;
            default: kullanim(1);
        }
        a += 2;
    }
    if (argc - a != 2 || (mod != 'c' && mod != 'd') || argv[1][1]) kullanim(1);
    T0 = simdi();
    tablo_init();
    return mod == 'c' ? sikistir(argv[a], argv[a + 1], agac, ir, B, elle) : ac(argv[a], argv[a + 1]);
}
