// gk2.c — GenomRekor fast coder ("bayrak" version, G19).
//   * The sequence is split into S contiguous streams that are coded in lockstep: at step i every stream codes its
//     i-th base. The network runs on all streams at once (matrix-matrix products: each weight is read once per step).
//   * Sliding window: every base costs one network evaluation; a slot attends to itself and the B-1 slots before it
//     (key/value ring buffer per stream). Measured equal in cost to the chunked scheme of gk.c for B = 512 and 1024
//     (B10, 16 Dec 2026).
//   * Deterministic: every output element of every product, every attention score and every sum is accumulated in a
//     fixed order that does not depend on the number of threads or on how the work is split. No FMA contraction, no
//     libm calls except sqrt on the decoding path. Same bits on any x86-64 machine with the same S and B.
//   * One 64-bit range coder; symbols are interleaved in stream order inside each step.
// Expert distributions are read from .pv files (4 x uint16 per base, whole genome order) in this version; the live
// multi-stream expert comes later.
//
// build: gcc -O3 -march=native -ffp-contract=off -fopenmp -o gk2 gk2.c -lm
// usage: gk2 t                                                          self tests
//        gk2 p model.bin seq.u8 A N S B [-x a.pv]... [-o cost.u16] [-F freq.u32]   cost of bases [A, A+N) as S streams, band B
//              (-F: the 4 coded frequencies of every base, for exact comparisons)
//        gk2 e model.bin seq.u8 A N S B out.gk2 [-x a.pv]...           encode bases [A, A+N)
//        gk2 d model.bin in.gk2 out.u8 [-x a.pv | -v BUTCE] [-n STEPS] [-c orig.u8]   decode (A, N, S, B from the header);
//              -n: stop after STEPS steps (timing on a prefix; nothing written), -c: compare with the original while decoding
//        gk2 D model.bin prefix A N S B G nseg out.u8 [-v BUTCE] [-c orig.u8] [-n STEPS]
//              decode straight from the segment files prefix.%06d (as E writes them), waiting for each prefix.%06d.ok;
//              same arithmetic as d on the file J would join, so decoding can start while segments are still being encoded
//        gk2 E model.bin seq.u8 A N S B G prefix [-k K -K NK] -x a.pv   encode segments of G steps (k = K, K+NK, ...) in parallel jobs
//        gk2 J out.gk2 A N S B G nseg prefix                            join the segments into one file (decoded by d)
//        -v BUTCE in place of -x: live multi-stream VisionC as the expert (budget as VisionC's -M, e.g. 13.7G)
//        gk2 W model.bin STEP out.gkw [model_q.bin]                    weights: quantize matrices (step STEP * std) and range-code them;
//                                                                       model_q.bin = the model the decoder will rebuild (encode with it)
//        gk2 w in.gkw model_q.bin                                       rebuild the model from a weights file
// build with live VisionC: gcc ... -DVC_LIB -c visionc_cok.c -o vc_lib.o; gcc ... -DVC_LIVE gk2.c vc_lib.o -lm
// threads: OMP_NUM_THREADS (results do not depend on it)
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <omp.h>
#include <xmmintrin.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>
#ifdef __FAST_MATH__
#error "build without -ffast-math"
#endif

typedef float v16 __attribute__((vector_size(64)));
typedef float v16u __attribute__((vector_size(64), aligned(4), may_alias));
typedef int vi16 __attribute__((vector_size(64)));
#define LD(p) (*(const v16u *)(p))
#define ST(p, v) (*(v16u *)(p) = (v))
#define die(...) do { fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); exit(1); } while (0)

// ---------------------------------------------------------------- deterministic scalar math (double)
static double d_ldexp(double x, int k) { union { double d; uint64_t u; } s; s.u = (uint64_t)(k + 1023) << 52; return x * s.d; }
static double d_exp(double x) {
    static const double c[14] = {1.0, 1.0, 1.0 / 2, 1.0 / 6, 1.0 / 24, 1.0 / 120, 1.0 / 720, 1.0 / 5040, 1.0 / 40320, 1.0 / 362880, 1.0 / 3628800, 1.0 / 39916800, 1.0 / 479001600, 1.0 / 6227020800.0};
    if (x < -700.0) return 0.0;
    if (x > 700.0) x = 700.0;
    double y = x * 1.4426950408889634074; int k = (int)(y < 0 ? y - 0.5 : y + 0.5);
    double r = x - k * 0.693147180369123816490; r -= k * 1.90821492927058770002e-10;
    double p = c[13]; for (int i = 12; i >= 0; i--) p = p * r + c[i];
    return d_ldexp(p, k);
}
static double d_log(double x) {
    union { double d; uint64_t u; } s; s.d = x; int e = (int)((s.u >> 52) & 0x7ff) - 1023;
    s.u = (s.u & 0x000fffffffffffffull) | 0x3ff0000000000000ull; double m = s.d;
    if (m > 1.4142135623730951) { m *= 0.5; e++; }
    double z = (m - 1.0) / (m + 1.0), z2 = z * z, p = 0.0;
    for (int i = 21; i >= 1; i -= 2) p = p * z2 + 1.0 / i;
    return 2.0 * z * p + e * 0.6931471805599453094;
}
static double d_erfc(double x) {
    double z = x < 0 ? -x : x, t = 1.0 / (1.0 + 0.5 * z);
    double a = t * d_exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    return x >= 0 ? a : 2.0 - a;
}
// sin and cos for 0 <= x < 2^26 * pi/2: pi/2 = P1 + P2 + P3 with P1, P2 of 26 significant bits, so n * P1 and n * P2 are exact
static void d_sincos(double x, double *s, double *c) {
    const double P1 = 0x1.921fb50000000p+0, P2 = 0x1.110b460000000p-26, P3 = 0x1.1a62633145c07p-54;
    long n = (long)(x * 0.63661977236758134308 + 0.5);
    double r = x - (double)n * P1; r -= (double)n * P2; r -= (double)n * P3;
    double r2 = r * r;
    double sn = r * (1 + r2 * (-1.0 / 6 + r2 * (1.0 / 120 + r2 * (-1.0 / 5040 + r2 * (1.0 / 362880 + r2 * (-1.0 / 39916800 + r2 * (1.0 / 6227020800.0 + r2 * (-1.0 / 1307674368000.0))))))));
    double cs = 1 + r2 * (-1.0 / 2 + r2 * (1.0 / 24 + r2 * (-1.0 / 720 + r2 * (1.0 / 40320 + r2 * (-1.0 / 3628800 + r2 * (1.0 / 479001600 + r2 * (-1.0 / 87178291200.0 + r2 * (1.0 / 20922789888000.0))))))));
    switch (n & 3) { case 0: *s = sn; *c = cs; break; case 1: *s = cs; *c = -sn; break; case 2: *s = -sn; *c = -cs; break; default: *s = -cs; *c = sn; }
}

// ---------------------------------------------------------------- deterministic float32 vector kernels
static inline float hsum16(v16 s) {     // fixed reduction tree 16 -> 8 -> 4 -> 2 -> 1
    float t[16]; memcpy(t, &s, 64);
    float a0 = t[0] + t[8], a1 = t[1] + t[9], a2 = t[2] + t[10], a3 = t[3] + t[11], a4 = t[4] + t[12], a5 = t[5] + t[13], a6 = t[6] + t[14], a7 = t[7] + t[15];
    float b0 = a0 + a4, b1 = a1 + a5, b2 = a2 + a6, b3 = a3 + a7;
    float c0 = b0 + b2, c1 = b1 + b3;
    return c0 + c1;
}
// the one dot product of this file: columns in order, 16 lanes, then the fixed tree (n % 16 == 0)
static inline float dot1(const float *a, const float *b, int n) { v16 s = {0}; for (int i = 0; i < n; i += 16) s += LD(a + i) * LD(b + i); return hsum16(s); }
static inline v16 splat(float f) { v16 v; for (int i = 0; i < 16; i++) v[i] = f; return v; }
// bf16 storage (-DBF16W: matrix weights, -DBF16KV: keys and values). Conversion float -> bf16 rounds to nearest even with
// integer operations, bf16 -> float is exact: identical on every machine. Training ran its matrix products and attention in
// bf16 (autocast), so bf16 storage follows the precision the network was trained with.
typedef unsigned short u16x16 __attribute__((vector_size(32), aligned(2), may_alias));
typedef unsigned int u32x16 __attribute__((vector_size(64)));
static inline v16 bf2f(const uint16_t *p) { u16x16 h = *(const u16x16 *)p; u32x16 w = __builtin_convertvector(h, u32x16) << 16; return (v16)w; }
static inline uint16_t f2bf(float f) { uint32_t u; memcpy(&u, &f, 4); u += 0x7FFFu + ((u >> 16) & 1u); return (uint16_t)(u >> 16); }
#ifdef BF16W
typedef uint16_t wt;
#define LDW(p) bf2f(p)
#else
typedef float wt;
#define LDW(p) LD(p)
#endif
#if defined(I8KV)
// -DI8KV: keys and values as int8 with one float scale per (slot, head); q.k accumulates q[c] * int8 over c, then * scale
typedef int8_t kvt;
#include <immintrin.h>
static inline v16 i82f(const int8_t *p) {     // exact int8 -> float (GCC turns the generic version into byte-by-byte loads)
#ifdef __AVX512F__
    return (v16)_mm512_cvtepi32_ps(_mm512_cvtepi8_epi32(_mm_loadu_si128((const __m128i *)p)));
#else
    __m256 lo = _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)p)));
    __m256 hi = _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(p + 8))));
    v16 r; memcpy(&r, &lo, 32); memcpy((char *)&r + 32, &hi, 32); return r;
#endif
}
#define LDK(p) i82f(p)
#elif defined(BF16KV)
typedef uint16_t kvt;
#define LDK(p) bf2f(p)
#define TOKV(f) f2bf(f)
#else
typedef float kvt;
#define LDK(p) LD(p)
#define TOKV(f) (f)
#endif
#ifdef I8KV
// quantize n floats to int8 with scale max|x| / 127 (round half away from zero); returns the scale
static inline float q8(int8_t *dst, long stride, const float *x, int n) {
    float m = 0.0f; for (int i = 0; i < n; i++) { float a = x[i] < 0 ? -x[i] : x[i]; if (a > m) m = a; }
    if (m == 0.0f) { for (int i = 0; i < n; i++) dst[i * stride] = 0; return 0.0f; }
    float inv = 127.0f / m;
    for (int i = 0; i < n; i++) { float q = x[i] * inv; int r = (int)(q >= 0.0f ? q + 0.5f : q - 0.5f); if (r > 127) r = 127; if (r < -127) r = -127; dst[i * stride] = (int8_t)r; }
    return m / 127.0f;
}
#endif
static inline v16 vexp_neg(v16 x) {     // exp for x <= 0 (clamped at -87), float32
    const v16 lo = splat(-87.0f); vi16 m = x < lo; x = (v16)(((vi16)lo & m) | ((vi16)x & ~m));
    v16 kf = x * splat(1.44269504088896341f) - splat(0.5f);
    vi16 k = __builtin_convertvector(kf, vi16); v16 kk = __builtin_convertvector(k, v16);
    v16 r = x - kk * splat(0.693359375f); r = r - kk * splat(-2.12194440e-4f);
    v16 p = splat(1.0f / 720); p = p * r + splat(1.0f / 120); p = p * r + splat(1.0f / 24); p = p * r + splat(1.0f / 6); p = p * r + splat(0.5f); p = p * r + splat(1.0f); p = p * r + splat(1.0f);
    vi16 e = (k + 127) << 23;
    return p * (v16)e;
}
// Y[s][r] (op)= sum_c W[r][c] * X[s][c] for s < S, r < rows. Each element is accumulated exactly like dot1 (columns in
// order, 16 lanes, fixed tree), whatever the tiling, so the result does not depend on threads or blocking.
// epi: 0 store, 1 store gelu(value) (table g), 2 add to Y. rows % 4 == 0, cols % 16 == 0.
static inline float epi_f(int epi, const float *g, float y, float v) {
    if (epi == 2) return y + v;
    if (epi == 1) { if (v >= 8.0f) return v; if (v <= -8.0f) return 0.0f; float u = (v + 8.0f) * 256.0f; int i = (int)u; float fr = u - (float)i; return g[i] + fr * (g[i + 1] - g[i]); }
    return v;
}
static void gemm(float *Y, const float *X, const wt *W, int S, int rows, int cols, int epi, const float *g) {
    #pragma omp for schedule(static)
    for (int r0 = 0; r0 < rows; r0 += 4) {
        const wt *w0 = W + (size_t)r0 * cols, *w1 = w0 + cols, *w2 = w1 + cols, *w3 = w2 + cols;
        int s0 = 0;
        for (; s0 + 4 <= S; s0 += 4) {
            const float *x0 = X + (size_t)s0 * cols, *x1 = x0 + cols, *x2 = x1 + cols, *x3 = x2 + cols;
            v16 a00 = {0}, a01 = {0}, a02 = {0}, a03 = {0}, a10 = {0}, a11 = {0}, a12 = {0}, a13 = {0};
            v16 a20 = {0}, a21 = {0}, a22 = {0}, a23 = {0}, a30 = {0}, a31 = {0}, a32 = {0}, a33 = {0};
            for (int c = 0; c < cols; c += 16) {
                v16 W0 = LDW(w0 + c), W1 = LDW(w1 + c), W2 = LDW(w2 + c), W3 = LDW(w3 + c);
                v16 X0 = LD(x0 + c), X1 = LD(x1 + c), X2 = LD(x2 + c), X3 = LD(x3 + c);
                a00 += W0 * X0; a01 += W0 * X1; a02 += W0 * X2; a03 += W0 * X3;
                a10 += W1 * X0; a11 += W1 * X1; a12 += W1 * X2; a13 += W1 * X3;
                a20 += W2 * X0; a21 += W2 * X1; a22 += W2 * X2; a23 += W2 * X3;
                a30 += W3 * X0; a31 += W3 * X1; a32 += W3 * X2; a33 += W3 * X3;
            }
            v16 *acc[4][4] = {{&a00, &a10, &a20, &a30}, {&a01, &a11, &a21, &a31}, {&a02, &a12, &a22, &a32}, {&a03, &a13, &a23, &a33}};
            for (int k = 0; k < 4; k++) { float *y = Y + (size_t)(s0 + k) * rows + r0; for (int j = 0; j < 4; j++) y[j] = epi_f(epi, g, y[j], hsum16(*acc[k][j])); }
        }
        for (; s0 < S; s0++) {
            const float *x0 = X + (size_t)s0 * cols; v16 a0 = {0}, a1 = {0}, a2 = {0}, a3 = {0};
            for (int c = 0; c < cols; c += 16) { v16 X0 = LD(x0 + c); a0 += LDW(w0 + c) * X0; a1 += LDW(w1 + c) * X0; a2 += LDW(w2 + c) * X0; a3 += LDW(w3 + c) * X0; }
            float *y = Y + (size_t)s0 * rows + r0;
            y[0] = epi_f(epi, g, y[0], hsum16(a0)); y[1] = epi_f(epi, g, y[1], hsum16(a1)); y[2] = epi_f(epi, g, y[2], hsum16(a2)); y[3] = epi_f(epi, g, y[3], hsum16(a3));
        }
    }
}

// ---------------------------------------------------------------- model (same file format as gk.c: GKM1, written by exp.py)
#define MAXL 32
#define MAXE 8
typedef struct {
    int d, L, H, mlp, ctx, ne, K, dh, nf_in;
    float *emb, *fx, *gw, *gb, *n1[MAXL], *n2[MAXL], *nf, *ow, *ob;
    const wt *qkv[MAXL], *proj[MAXL], *fc1[MAXL], *fc2[MAXL];       // matrix weights (bf16 copies with -DBF16W)
    float fr[64];            // rotary frequencies (float32, as in training)
    float gelu[4098];
    float *blob; size_t nparam;
} Model;
static void model_load(Model *M, const char *path) {
    FILE *f = fopen(path, "rb"); if (!f) die("cannot open %s", path);
    char mg[4]; int hd[7];
    if (fread(mg, 1, 4, f) != 4 || memcmp(mg, "GKM1", 4) || fread(hd, 4, 7, f) != 7) die("bad model file");
    M->d = hd[0]; M->L = hd[1]; M->H = hd[2]; M->mlp = hd[3]; M->ctx = hd[4]; M->ne = hd[5]; M->K = hd[6]; M->dh = M->d / M->H; M->nf_in = 5 * M->ne;
    if (M->L > MAXL || M->d % 16 || M->dh % 16 || M->dh > 128 || M->K != 4 || M->ne > MAXE) die("unsupported model shape");
    int d = M->d; size_t n = (size_t)256 * d + (M->ne ? (size_t)d * M->nf_in + (size_t)M->ne * d + M->ne : 0) + (size_t)M->L * (2 * (size_t)d + 3 * (size_t)d * d + (size_t)d * d + 2 * (size_t)M->mlp * d * d) + d + 4 * (size_t)d + 4;
    M->nparam = n; M->blob = aligned_alloc(64, (n * 4 + 63) / 64 * 64);
    if (fread(M->blob, 4, n, f) != n) die("model file too short"); if (fgetc(f) != EOF) die("model file too long"); fclose(f);
    float *p = M->blob;
    M->emb = p; p += 256 * d;
    if (M->ne) { M->fx = p; p += d * M->nf_in; M->gw = p; p += M->ne * d; M->gb = p; p += M->ne; }
    for (int l = 0; l < M->L; l++) {
        float *mq, *mp, *m1, *m2;
        M->n1[l] = p; p += d; mq = p; p += 3 * d * d; mp = p; p += d * d; M->n2[l] = p; p += d; m1 = p; p += M->mlp * d * d; m2 = p; p += M->mlp * d * d;
#ifdef BF16W
        float *src[4] = {mq, mp, m1, m2}; size_t sz[4] = {(size_t)3 * d * d, (size_t)d * d, (size_t)M->mlp * d * d, (size_t)M->mlp * d * d}; uint16_t *dst[4];
        for (int k = 0; k < 4; k++) { dst[k] = aligned_alloc(64, (sz[k] * 2 + 63) / 64 * 64); for (size_t i = 0; i < sz[k]; i++) dst[k][i] = f2bf(src[k][i]); }
        M->qkv[l] = dst[0]; M->proj[l] = dst[1]; M->fc1[l] = dst[2]; M->fc2[l] = dst[3];
#else
        M->qkv[l] = mq; M->proj[l] = mp; M->fc1[l] = m1; M->fc2[l] = m2;
#endif
    }
    M->nf = p; p += d; M->ow = p; p += 4 * d; M->ob = p; p += 4;
    for (int i = 0; i < M->dh / 2; i++) M->fr[i] = (float)d_exp(-((double)(2 * i) / M->dh) * 9.21034037197618273607);      // 10000^(-2i/dh)
    for (int i = 0; i <= 4097; i++) { double x = -8.0 + i / 256.0; M->gelu[i] = (float)(0.5 * x * d_erfc(-x * 0.70710678118654752440)); }
}
static inline float gelu_t(const Model *M, float x) {
    if (x >= 8.0f) return x;
    if (x <= -8.0f) return 0.0f;
    float u = (x + 8.0f) * 256.0f; int i = (int)u; float fr = u - (float)i;
    return M->gelu[i] + fr * (M->gelu[i + 1] - M->gelu[i]);
}
static void rmsnorm(float *y, const float *x, const float *g, int d) {
    float ms = dot1(x, x, d) / (float)d, r = 1.0f / sqrtf(ms + 1e-6f);
    for (int i = 0; i < d; i++) y[i] = x[i] * r * g[i];
}

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
#ifdef PROF
static double PT[10], PL; static const char *PN[10] = {"embed", "norm1", "qkv", "attention", "proj", "norm2", "fc1", "fc2", "final", "outside"};
#define PMARK(k) do { if (omp_get_thread_num() == 0) { double t_ = now(); PT[k] += t_ - PL; PL = t_; } } while (0)
#else
#define PMARK(k) do { } while (0)
#endif

// ---------------------------------------------------------------- the batch: S streams evaluated together
typedef struct {
    int S, B;
    kvt *Kt;                 // [S][L][H][B/64][dh][64]  rotated keys: 64-slot blocks, each block dimension-major and contiguous
    kvt *V;                  // [S][L][H][B][dh]        values: per head, slot-major and contiguous
    float *X, *Hn, *Q, *A, *U, *sc;    // [S][d], [S][d], [S][3d], [S][d], [S][mlp d], [S][H][B]
    float *ks, *vsc;                   // int8 KV: scales [S][L][H][B] for keys and values
} Batch;
static void batch_alloc(Batch *T, const Model *M, int S, int B) {
    if (B % 64 || B < 64) die("band must be a positive multiple of 64");
    T->S = S; T->B = B; size_t d = M->d;
    T->Kt = aligned_alloc(64, sizeof(kvt) * S * M->L * d * B); T->V = aligned_alloc(64, sizeof(kvt) * S * M->L * B * d);
    if (!T->Kt || !T->V) die("out of memory for key/value buffers");
    T->X = aligned_alloc(64, 4 * S * d); T->Hn = aligned_alloc(64, 4 * S * d); T->Q = aligned_alloc(64, 12 * S * d); T->A = aligned_alloc(64, 4 * S * d);
    T->U = aligned_alloc(64, 4 * S * M->mlp * d); T->sc = aligned_alloc(64, sizeof(float) * S * M->H * B);
    T->ks = aligned_alloc(64, sizeof(float) * S * M->L * M->H * B); T->vsc = aligned_alloc(64, sizeof(float) * S * M->L * M->H * B);
}
// One network evaluation for every stream at slot t (the same t for all streams: lockstep).
// idx[s]: 4-mer of the 4 bases before the predicted one; ft[s]: 5*ne features; lp[s]: ne x 4 log-probabilities.
// Writes prob[s][4] (double).
// t0: first slot of this run (0, or a multiple of B when an encoder segment starts with a warm-up): slots t0..t are valid.
static void net_step(const Model *M, Batch *T, long t, long t0, const int *idx, const float *ft, const float *lp, double *prob) {
    const int d = M->d, dh = M->dh, hp = dh / 2, H = M->H, S = T->S, B = T->B, L = M->L, md = M->mlp * d;
    if (t0 % B) die("internal: run start not a multiple of B");
    const int ring = (int)(t % B), nr = t - t0 + 1 < B ? (int)(t - t0 + 1) : B;      // valid ring slots: 0 .. nr-1
    float cs[64], sn[64];
    for (int i = 0; i < hp; i++) { double s, c; d_sincos((double)t * (double)M->fr[i], &s, &c); cs[i] = (float)c; sn[i] = (float)s; }
    const v16 vs = splat(1.0f / sqrtf((float)dh));
#ifdef PROF
    { double t_ = now(); if (PL > 0) PT[9] += t_ - PL; PL = t_; }
#endif
    #pragma omp parallel
    {
        #pragma omp for schedule(static)
        for (int s = 0; s < S; s++) {
            float *x = T->X + (size_t)s * d; memcpy(x, M->emb + (size_t)idx[s] * d, 4 * d);
            if (M->ne) { const float *f = ft + (size_t)s * M->nf_in; for (int r = 0; r < d; r++) { float a = 0.0f; const float *w = M->fx + (size_t)r * M->nf_in; for (int c = 0; c < M->nf_in; c++) a += w[c] * f[c]; x[r] += a; } }
        }
        PMARK(0);
        for (int l = 0; l < L; l++) {
            #pragma omp for schedule(static)
            for (int s = 0; s < S; s++) rmsnorm(T->Hn + (size_t)s * d, T->X + (size_t)s * d, M->n1[l], d);
            PMARK(1);
            gemm(T->Q, T->Hn, M->qkv[l], S, 3 * d, d, 0, NULL);
            PMARK(2);
            #pragma omp for schedule(static)
            for (int sh = 0; sh < S * H; sh++) {
                int s = sh / H, hd = sh % H;
                float *q = T->Q + (size_t)s * 3 * d, *qq = q + hd * dh, *kk = q + d + hd * dh, *vv = q + 2 * d + hd * dh;
                for (int i = 0; i < hp; i++) {
                    float qa = qq[2 * i], qb = qq[2 * i + 1], ka = kk[2 * i], kb = kk[2 * i + 1];
                    qq[2 * i] = qa * cs[i] - qb * sn[i]; qq[2 * i + 1] = qa * sn[i] + qb * cs[i];
                    kk[2 * i] = ka * cs[i] - kb * sn[i]; kk[2 * i + 1] = ka * sn[i] + kb * cs[i];
                }
                kvt *Kh = T->Kt + (((size_t)s * L + l) * H + hd) * (size_t)dh * B;       // this head's key blocks
                kvt *Vh = T->V + (((size_t)s * L + l) * H + hd) * (size_t)B * dh;        // this head's values
#ifdef I8KV
                float *ksh = T->ks + (((size_t)s * L + l) * H + hd) * B, *vsh = T->vsc + (((size_t)s * L + l) * H + hd) * B;
                ksh[ring] = q8(Kh + (size_t)(ring >> 6) * dh * 64 + (ring & 63), 64, kk, dh);
                vsh[ring] = q8(Vh + (size_t)ring * dh, 1, vv, dh);
#else
                { kvt *kb = Kh + (size_t)(ring >> 6) * dh * 64 + (ring & 63); for (int c = 0; c < dh; c++) kb[(size_t)c * 64] = TOKV(kk[c]); }
                for (int c = 0; c < dh; c++) Vh[(size_t)ring * dh + c] = TOKV(vv[c]);
#endif
                // scores over ring slots 0 .. nr-1, dimension by dimension
                float *sc = T->sc + (size_t)sh * B; int n16 = (nr + 15) & ~15;
                // every slot accumulates q[c] * k[c][slot] over c = 0 .. dh-1 in order, starting from 0 (64 slots per pass in registers)
                int i0 = 0;
                for (; i0 + 64 <= n16; i0 += 64) {
                    v16 s0 = {0}, s1 = {0}, s2 = {0}, s3 = {0}; const kvt *kb = Kh + (size_t)(i0 >> 6) * dh * 64;
                    const char *pf = (const char *)(kb + (size_t)dh * 64);           // next block (or the values, after the last one)
                    if (i0 + 64 >= n16) pf = (const char *)Vh;
                    for (int c = 0; c < dh; c++) {
                        for (int k = 0; k < (int)(64 * sizeof(kvt)); k += 64) __builtin_prefetch(pf + (size_t)c * 64 * sizeof(kvt) + k, 0, 3);   // row c of the next block
                        v16 qc = splat(qq[c]); const kvt *kc = kb + (size_t)c * 64; s0 += qc * LDK(kc); s1 += qc * LDK(kc + 16); s2 += qc * LDK(kc + 32); s3 += qc * LDK(kc + 48);
                    }
                    ST(sc + i0, s0); ST(sc + i0 + 16, s1); ST(sc + i0 + 32, s2); ST(sc + i0 + 48, s3);
                }
                for (; i0 < n16; i0 += 16) { v16 s0 = {0}; const kvt *kb = Kh + (size_t)(i0 >> 6) * dh * 64 + (i0 & 63); for (int c = 0; c < dh; c++) s0 += splat(qq[c]) * LDK(kb + (size_t)c * 64); ST(sc + i0, s0); }
#ifdef I8KV
                for (int i = 0; i < n16; i += 16) ST(sc + i, LD(sc + i) * LD(ksh + i));
#endif
                float mx = sc[0]; for (int i = 1; i < nr; i++) if (sc[i] > mx) mx = sc[i];
                v16 vm = splat(mx), acc = {0};
                for (int i = 0; i < n16; i += 16) {
                    v16 e = vexp_neg((LD(sc + i) - vm) * vs);
                    if (i + 16 > nr) for (int k = nr - i; k < 16; k++) e[k] = 0.0f;
                    ST(sc + i, e); acc += e;
                }
                float inv = 1.0f / hsum16(acc);
#ifdef I8KV
                for (int i = 0; i < n16; i += 16) ST(sc + i, LD(sc + i) * LD(vsh + i));     // value scale folded into the weight
#endif
                float *a = T->A + (size_t)s * d + hd * dh;
                // every output element accumulates p[slot] * v[slot][c] over slots 0 .. nr-1 in order
                if (dh == 64) {
                    v16 o0 = {0}, o1 = {0}, o2 = {0}, o3 = {0};
                    for (int i = 0; i < nr; i++) {
                        __builtin_prefetch((const char *)(Vh + (size_t)(i + 8) * dh), 0, 3);
                        v16 p = splat(sc[i] * inv); const kvt *vi = Vh + (size_t)i * dh; o0 += p * LDK(vi); o1 += p * LDK(vi + 16); o2 += p * LDK(vi + 32); o3 += p * LDK(vi + 48);
                    }
                    ST(a, o0); ST(a + 16, o1); ST(a + 32, o2); ST(a + 48, o3);
                } else for (int c = 0; c < dh; c += 16) { v16 o = {0}; for (int i = 0; i < nr; i++) o += splat(sc[i] * inv) * LDK(Vh + (size_t)i * dh + c); ST(a + c, o); }
            }
            PMARK(3);
            gemm(T->X, T->A, M->proj[l], S, d, d, 2, NULL);                  // x += proj(a)
            PMARK(4);
            #pragma omp for schedule(static)
            for (int s = 0; s < S; s++) rmsnorm(T->Hn + (size_t)s * d, T->X + (size_t)s * d, M->n2[l], d);
            PMARK(5);
            gemm(T->U, T->Hn, M->fc1[l], S, md, d, 1, M->gelu);              // u = gelu(fc1(h))
            PMARK(6);
            gemm(T->X, T->U, M->fc2[l], S, d, md, 2, NULL);                  // x += fc2(u)
            PMARK(7);
        }
        #pragma omp for schedule(static)
        for (int s = 0; s < S; s++) {
            float h[1024] __attribute__((aligned(64))); rmsnorm(h, T->X + (size_t)s * d, M->nf, d);
            double lg[4];
            for (int c = 0; c < 4; c++) lg[c] = (double)(dot1(M->ow + (size_t)c * d, h, d) + M->ob[c]);
            for (int e = 0; e < M->ne; e++) { float g = dot1(M->gw + (size_t)e * d, h, d) + M->gb[e]; for (int c = 0; c < 4; c++) lg[c] += (double)(g * lp[(size_t)s * 4 * M->ne + e * 4 + c]); }
            double m = lg[0]; for (int c = 1; c < 4; c++) if (lg[c] > m) m = lg[c];
            double z = 0.0, ex[4]; for (int c = 0; c < 4; c++) { ex[c] = d_exp(lg[c] - m); z += ex[c]; }
            for (int c = 0; c < 4; c++) prob[(size_t)s * 4 + c] = ex[c] / z;
        }
        PMARK(8);
    }
}

// ---------------------------------------------------------------- range coder (as gk.c)
#define PBITS 22
#define TOT (1u << PBITS)
typedef unsigned __int128 u128;
typedef struct { u128 low; uint64_t range, csize, nout; uint8_t cache; FILE *f; } Enc;
static void enc_init(Enc *e, FILE *f) { e->low = 0; e->range = ~0ull; e->cache = 0; e->csize = 1; e->f = f; e->nout = 0; }
static void enc_shift(Enc *e) {
    if ((uint64_t)e->low < 0xFF00000000000000ull || (uint64_t)(e->low >> 64) != 0) {
        uint8_t carry = (uint8_t)(e->low >> 64), t = e->cache;
        do { fputc((uint8_t)(t + carry), e->f); e->nout++; t = 0xFF; } while (--e->csize != 0);
        e->cache = (uint8_t)((uint64_t)e->low >> 56);
    }
    e->csize++; e->low = (e->low & (((u128)1 << 56) - 1)) << 8;
}
static void enc_sym(Enc *e, uint32_t cum, uint32_t fr) {
    uint64_t r = e->range >> PBITS; e->low += (u128)r * cum; e->range = r * fr;
    while (e->range < (1ull << 56)) { enc_shift(e); e->range <<= 8; }
}
static void enc_flush(Enc *e) { for (int i = 0; i < 9; i++) enc_shift(e); }
typedef struct { uint64_t code, range, r; FILE *f; } Dec;
static inline uint64_t dec_byte(Dec *d) { int c = fgetc(d->f); return c == EOF ? 0 : (uint64_t)c; }
static void dec_init(Dec *d, FILE *f) { d->f = f; d->range = ~0ull; d->code = 0; dec_byte(d); for (int i = 0; i < 8; i++) d->code = (d->code << 8) | dec_byte(d); }
static uint32_t dec_target(Dec *d) { d->r = d->range >> PBITS; uint64_t v = d->code / d->r; return v < TOT ? (uint32_t)v : TOT - 1; }
static void dec_consume(Dec *d, uint32_t cum, uint32_t fr) {
    d->code -= d->r * cum; d->range = d->r * fr;
    while (d->range < (1ull << 56)) { d->code = (d->code << 8) | dec_byte(d); d->range <<= 8; }
}
static void freqs(const double *p, uint32_t *f) {
    uint32_t s = 0; int b = 0;
    for (int c = 0; c < 4; c++) { f[c] = 1 + (uint32_t)(p[c] * (double)(TOT - 4)); s += f[c]; if (p[c] > p[b]) b = c; }
    if (s > TOT) die("frequency overflow");
    f[b] += TOT - s;
}

// ---------------------------------------------------------------- experts from .pv files (whole-genome order)
typedef struct { int ne; const uint16_t *pv[MAXE]; long len[MAXE]; const char *live; uint16_t *cur, *prev; } Experts;
// -v BUTCE: expert 0 is multi-stream VisionC running live (visionc_cok.c built with -DVC_LIB, linked in with -DVC_LIVE).
// Same streams as the network (S, ceil(N/S)); same call order as the dump run (DNACM_COK): for every step, the 4-base
// distributions of all streams, then learning from the step's bases. Rows are bit-identical to the dump's.
#ifdef VC_LIVE
int vc_ac(uint64_t n, int S, const char *butce);
void vc_tahmin(int64_t li, uint16_t *pv);
void vc_guncelle(int64_t li, const uint8_t *sym);
#else
static int vc_ac(uint64_t n, int S, const char *b) { (void)n; (void)S; (void)b; die("built without live VisionC (-DVC_LIVE + vc_lib.o)"); return 0; }
static void vc_tahmin(int64_t li, uint16_t *pv) { (void)li; (void)pv; }
static void vc_guncelle(int64_t li, const uint8_t *sym) { (void)li; (void)sym; }
#endif
static const void *map_file(const char *path, long *bytes) {     // read-only mapping: one copy in the page cache for every process
    int fd = open(path, O_RDONLY); if (fd < 0) die("cannot open %s", path);
    struct stat st; if (fstat(fd, &st)) die("cannot stat %s", path); long n = (long)st.st_size;
    void *b = n ? mmap(NULL, (size_t)n, PROT_READ, MAP_SHARED, fd, 0) : malloc(1); if (b == MAP_FAILED) die("cannot map %s", path);
    close(fd); *bytes = n; return b;
}
static void row_lp(const uint16_t *r, float *lp) {     // expert row (4 x uint16) -> log-probabilities (as cx.py)
    double v[4], s = 0.0;
    for (int c = 0; c < 4; c++) { v[c] = (double)r[c] + 0.5; s += v[c]; }
    for (int c = 0; c < 4; c++) lp[c] = (float)d_log(v[c] / s);
}
static void expert_lp(const Experts *X, int e, long g, float *lp) {     // log-probabilities of expert e at genome position g
    if (g < 0 || g >= X->len[e]) die("expert dump has no row for genome position %ld (dump not finished?)", g);
    const uint16_t *r = X->pv[e] + g * 4;
    if (!(r[0] | r[1] | r[2] | r[3])) die("expert dump row %ld is empty (dump not written there yet?)", g);
    row_lp(r, lp);
}

// ---------------------------------------------------------------- the coder
// Bases [A, A+N) are split into S streams of length ceil(N/S) (the last one shorter). Step i codes base i of every
// stream that has one, streams in order. Step i >= 1 uses network slot i-1.
// Network inputs for step i (i >= 1): 4-mer of the stream's previous 4 bases, expert features (rows from .pv files, or
// the live expert's rows for this step and the previous one).
static void step_feats(const Model *M, const Experts *X, const uint8_t *seq, long A, long N, int S, long Ls, long i, int *idx, float *ft, float *lp) {
    int ne = M->ne;
    for (int s = 0; s < S; s++) {
        long a = A + (long)s * Ls;                        // first base of stream s (genome position)
        long lim = A + N; long p = a + i;                 // genome position predicted
        long last = lim - 1 - a;                          // last local index of this stream (< i once the stream has ended)
        if (last < 0) { idx[s] = 0; for (int e = 0; e < 5 * ne; e++) ft[(size_t)s * 5 * ne + e] = 0.0f; for (int e = 0; e < 4 * ne; e++) lp[(size_t)s * 4 * ne + e] = 0.0f; continue; }
        const uint8_t *q = seq + a; int k = 0;
        for (int j = 4; j >= 1; j--) { long u = i - j; if (u < 0) u = 0; if (u > last) u = last; k = k * 4 + q[u]; }
        idx[s] = k;
        for (int e = 0; e < ne; e++) {
            float *l = lp + (size_t)s * 4 * ne + 4 * e;
            if (X->live) row_lp(X->cur + 4 * s, l); else expert_lp(X, e, p < lim ? p : lim - 1, l);
            float *f = ft + (size_t)s * 5 * ne; for (int c = 0; c < 4; c++) f[4 * e + c] = l[c] * 0.25f;
            float pc = 0.0f;
            if (i > 1 && i - 1 <= last) { float lq[4]; if (X->live) row_lp(X->prev + 4 * s, lq); else expert_lp(X, e, p - 1, lq); pc = -lq[q[i - 1]]; }
            f[4 * ne + e] = pc * 0.25f;
        }
    }
}
static void sym_freqs(const double *pr, uint32_t *f, uint32_t *cum) { freqs(pr, f); cum[0] = 0; for (int c = 0; c < 4; c++) cum[c + 1] = cum[c] + f[c]; }

// 'p': cost only; 'e': encode (one segment); 'd': decode. With G > 0 (segmented file), the decoder restarts the range
// decoder at the start of every segment of G steps (segment k at byte offset off[k] of f).
static long RUN_STEPS = 0;              // decoder: stop after this many steps (0: all); for timing on a prefix
static const uint8_t *RUN_ORIG = NULL;  // decoder: original bases (genome-indexed) to compare against while decoding
static long RUN_BAD = 0, RUN_CHECKED = 0; static double RUN_VC = 0.0;
static uint8_t *map_seq(const char *path, long A, long N) {      // bases [A, A+N) of a sequence file, indexed by genome position
    long b; const uint8_t *m = map_file(path, &b); if (A < 0 || N < 0 || A + N > b) die("range beyond sequence %s", path);
    return (uint8_t *)m;
}
static uint32_t *RUN_FQ = NULL;          // p -F: the four coded frequencies of every base (exact check of the probabilities)
static long prefix_bases(long N, int S) {           // bases the run touches: all of them, or with -n the first RUN_STEPS of every stream
    long Ls = (N + S - 1) / S, nd = 0; if (RUN_STEPS <= 0 || RUN_STEPS >= Ls) return N;
    for (int s = 0; s < S; s++) { long a = (long)s * Ls, l = N - a < Ls ? N - a : Ls; if (l > 0) nd += l < RUN_STEPS ? l : RUN_STEPS; }
    return nd;
}
static const char *SEG_PREFIX = NULL; static FILE *SEG_F = NULL;      // mode D: segment files instead of one joined file
static FILE *seg_open(long k) {
    char nm[4096], ok[4120]; snprintf(nm, sizeof nm, "%s.%06ld", SEG_PREFIX, k); snprintf(ok, sizeof ok, "%s.ok", nm);
    for (int w = 0; access(ok, F_OK); w++) { if (w % 60 == 0) fprintf(stderr, "\nwaiting for segment %ld (%s)\n", k, ok); sleep(10); }
    if (SEG_F) fclose(SEG_F);
    SEG_F = fopen(nm, "rb"); if (!SEG_F) die("cannot open %s", nm); return SEG_F;
}
static double run(char mode, const Model *M, const Experts *X, uint8_t *seq, long A, long N, int S, int B, Enc *en, Dec *de, uint16_t *cost, double *secs,
                  long G, FILE *df, const uint64_t *off) {
    long Ls = (N + S - 1) / S, Le = RUN_STEPS > 0 && RUN_STEPS < Ls ? RUN_STEPS : Ls; int ne = M->ne;
    Batch T; batch_alloc(&T, M, S, B);
    int *idx = calloc(S, sizeof(int)); float *ft = calloc((size_t)S * 5 * MAXE, sizeof(float)), *lp = calloc((size_t)S * 4 * MAXE, sizeof(float));
    double *prob = calloc((size_t)S * 4, sizeof(double)), bits = 0.0, t0 = now(); long done = 0;
    uint8_t *ysym = calloc(S, 1); Experts *XL = (Experts *)X;
    if (X->live) {
        if (ne != 1) die("-v needs a network with exactly one expert");
        if (!vc_ac((uint64_t)N, S, X->live)) die("VisionC setup failed");
        XL->cur = calloc((size_t)S * 4, 2); XL->prev = calloc((size_t)S * 4, 2);
    }
    for (long i = 0; i < Le; i++) {
        if (mode == 'd' && G > 0 && i % G == 0) {
            if (SEG_PREFIX) dec_init(de, seg_open(i / G));
            else { if (fseek(df, (long)off[i / G], SEEK_SET)) die("bad segment offset"); dec_init(de, df); }
        }
        if (X->live) { double tv = now(); uint16_t *t = XL->prev; XL->prev = XL->cur; XL->cur = t; vc_tahmin(i, XL->cur); RUN_VC += now() - tv; }      // rows for base i of every stream
        if (i > 0) { step_feats(M, X, seq, A, N, S, Ls, i, idx, ft, lp); net_step(M, &T, i - 1, 0, idx, ft, lp, prob); }
        for (int s = 0; s < S; s++) {
            long a = A + (long)s * Ls; if (a + i >= A + N) continue;     // stream s has no base i
            double pr[4]; if (i == 0) pr[0] = pr[1] = pr[2] = pr[3] = 0.25; else memcpy(pr, prob + (size_t)s * 4, sizeof pr);
            uint32_t f[4], cum[5]; sym_freqs(pr, f, cum);
            int y;
            if (mode == 'd') { uint32_t v = dec_target(de); y = 0; while (cum[y + 1] <= v) y++; dec_consume(de, cum[y], f[y]); seq[a + i] = (uint8_t)y;
                               if (RUN_ORIG) { RUN_CHECKED++; if (RUN_ORIG[a + i] != y && RUN_BAD++ == 0) fprintf(stderr, "\nMISMATCH at genome position %ld (step %ld, stream %d)\n", a + i, i, s); } }
            else { y = seq[a + i]; if (mode == 'e') enc_sym(en, cum[y], f[y]); }
            double c = -log2((double)f[y] / (double)TOT); bits += c; done++;
            if (cost) { double v = c * 1000.0 + 0.5; cost[a + i - A] = v > 65535.0 ? 65535 : (uint16_t)v; }
            if (RUN_FQ) memcpy(RUN_FQ + (size_t)(a + i - A) * 4, f, 16);
            ysym[s] = (uint8_t)y;
        }
        if (X->live) { double tv = now(); vc_guncelle(i, ysym); RUN_VC += now() - tv; }      // VisionC learns the step's bases
        if ((i & 1023) == 1023 || i == Le - 1) fprintf(stderr, "\rstep %ld / %ld  %ld bases  %.4f bit/base  %.1f bases/s  (VisionC %.1f%%)   ", i + 1, Ls, done, bits / (double)done, (double)done / (now() - t0), 100 * RUN_VC / (now() - t0));
    }
    fprintf(stderr, "\n"); *secs = now() - t0;
#ifdef PROF
    { double tt = 0; for (int k = 0; k < 10; k++) tt += PT[k]; fprintf(stderr, "profile (thread 0, %% of %.2f s):", tt); for (int k = 0; k < 10; k++) fprintf(stderr, " %s %.1f", PN[k], 100 * PT[k] / tt); fprintf(stderr, "\n"); }
#endif
    return bits;
}

// Segment encoder: segment k covers steps [k G, min((k+1) G, Ls)) and is range-coded on its own. The network state it
// needs is rebuilt by a warm-up: a slot depends on at most L (B-1) earlier slots (B-wide attention band, L layers), so
// starting the run W >= L (B-1) slots earlier, at a multiple of B, gives the decoder's exact probabilities for the
// segment. Experts must come from .pv files (the dump; identical to the live expert). Returns the model cost in bits.
static double run_seg(const Model *M, const Experts *X, const uint8_t *seq, long A, long N, int S, int B, long G, long k, FILE *out, uint64_t *nout) {
    long Ls = (N + S - 1) / S, i0 = k * G, i1 = (k + 1) * G < Ls ? (k + 1) * G : Ls;
    long W = (long)M->L * (B - 1), ts = i0 - 1 - W;                  // first slot of the warm-up
    ts = ts <= 0 ? 0 : ts / B * B;
    long ist = ts == 0 ? 0 : ts + 1;                                 // first step run
    Batch T; batch_alloc(&T, M, S, B);
    int *idx = calloc(S, sizeof(int)); float *ft = calloc((size_t)S * 5 * MAXE, sizeof(float)), *lp = calloc((size_t)S * 4 * MAXE, sizeof(float));
    double *prob = calloc((size_t)S * 4, sizeof(double)), bits = 0.0;
    Enc en; enc_init(&en, out);
    for (long i = ist; i < i1; i++) {
        if (i > 0) { step_feats(M, X, seq, A, N, S, Ls, i, idx, ft, lp); net_step(M, &T, i - 1, ts, idx, ft, lp, prob); }
        if (i < i0) continue;                                       // warm-up
        for (int s = 0; s < S; s++) {
            long a = A + (long)s * Ls; if (a + i >= A + N) continue;
            double pr[4]; if (i == 0) pr[0] = pr[1] = pr[2] = pr[3] = 0.25; else memcpy(pr, prob + (size_t)s * 4, sizeof pr);
            uint32_t f[4], cum[5]; sym_freqs(pr, f, cum);
            int y = seq[a + i]; enc_sym(&en, cum[y], f[y]); bits += -log2((double)f[y] / (double)TOT);
        }
    }
    enc_flush(&en); *nout = en.nout;
    free(T.Kt); free(T.V); free(T.X); free(T.Hn); free(T.Q); free(T.A); free(T.U); free(T.sc); free(T.ks); free(T.vsc); free(idx); free(ft); free(lp); free(prob);
    return bits;
}

// ---------------------------------------------------------------- self tests

// ---------------------------------------------------------------- weights file (.gkw): quantized matrices, range coded
// Matrices (emb, fx, gw, qkv, proj, fc1, fc2, ow) are stored as integers k with one step dl per tensor (dl = STEP * std
// of the tensor) and decoded as (float)((double)k * dl); norm gains and biases stay float32. Per tensor: kind byte,
// then raw floats, or dl (double), kmin (int32), nsym (uint32) and the symbol counts (LEB128). After all tensor headers
// one range-coded stream holds every quantized symbol in tensor order, coded with the tensor's normalized counts.
typedef struct { size_t off, n; int q; } Tens;
static int tens_list(const int *hd, Tens *T) {     // tensor layout of a GKM1 model, in file order (as model_load / quant.py)
    int d = hd[0], L = hd[1], mlp = hd[3], ne = hd[5], nt = 0; size_t o = 0;
#define TT(cnt, quant) do { T[nt].off = o; T[nt].n = (size_t)(cnt); T[nt].q = (quant); o += T[nt].n; nt++; } while (0)
    TT(256 * d, 1);
    if (ne) { TT((size_t)d * 5 * ne, 1); TT((size_t)ne * d, 1); TT(ne, 0); }
    for (int l = 0; l < L; l++) { TT(d, 0); TT((size_t)3 * d * d, 1); TT((size_t)d * d, 1); TT(d, 0); TT((size_t)mlp * d * d, 1); TT((size_t)mlp * d * d, 1); }
    TT(d, 0); TT(4 * d, 1); TT(4, 0);
#undef TT
    return nt;
}
static void put_vu(FILE *f, uint64_t v) { while (v >= 128) { fputc((int)(v & 127) | 128, f); v >>= 7; } fputc((int)v, f); }
static uint64_t get_vu(FILE *f) { uint64_t v = 0; int sh = 0, c; do { c = fgetc(f); if (c == EOF || sh > 63) die("bad weights file"); v |= (uint64_t)(c & 127) << sh; sh += 7; } while (c & 128); return v; }
static void norm_counts(const uint32_t *c, uint32_t nsym, uint32_t *f, uint32_t *cum) {     // counts -> frequencies summing to TOT
    uint64_t n = 0; uint32_t np = 0, best = 0, s = 0;
    for (uint32_t j = 0; j < nsym; j++) { n += c[j]; np += c[j] > 0; if (c[j] > c[best]) best = j; }
    if (!n || np > TOT / 2) die("bad symbol counts");
    for (uint32_t j = 0; j < nsym; j++) { f[j] = c[j] ? 1 + (uint32_t)(((uint64_t)c[j] * (TOT - np)) / n) : 0; s += f[j]; }
    f[best] += TOT - s; cum[0] = 0; for (uint32_t j = 0; j < nsym; j++) cum[j + 1] = cum[j] + f[j];
}
static void read_gkm(const char *path, int *hd, float **w, size_t *n) {
    FILE *f = fopen(path, "rb"); if (!f) die("cannot open %s", path); char mg[4];
    if (fread(mg, 1, 4, f) != 4 || memcmp(mg, "GKM1", 4) || fread(hd, 4, 7, f) != 7) die("bad model file");
    fseek(f, 0, SEEK_END); long b = ftell(f); fseek(f, 32, SEEK_SET); *n = (size_t)(b - 32) / 4; *w = malloc(*n * 4);
    if (fread(*w, 4, *n, f) != *n) die("model file too short"); fclose(f);
}
static void write_gkm(const char *path, const int *hd, const float *w, size_t n) {
    FILE *f = fopen(path, "wb"); if (!f) die("cannot write %s", path); fwrite("GKM1", 1, 4, f); fwrite(hd, 4, 7, f); fwrite(w, 4, n, f); fclose(f);
}
static void weights_encode(const char *src, double step, const char *out, const char *qout) {
    int hd[7]; float *w; size_t n; read_gkm(src, hd, &w, &n);
    Tens T[8 + 6 * MAXL]; int nt = tens_list(hd, T); if (T[nt - 1].off + T[nt - 1].n != n) die("model size does not match its header");
    FILE *f = fopen(out, "wb"); if (!f) die("cannot write %s", out);
    fwrite("GKW1", 1, 4, f); fwrite(hd, 4, 7, f);
    int64_t **K = calloc(nt, sizeof *K); double *dl = calloc(nt, 8); int32_t *kmin = calloc(nt, 4); uint32_t *nsym = calloc(nt, 4), **cnt = calloc(nt, sizeof *cnt);
    for (int t = 0; t < nt; t++) {
        const float *x = w + T[t].off; size_t m = T[t].n;
        if (!T[t].q) { fputc(0, f); fwrite(x, 4, m, f); continue; }
        double mu = 0, v = 0; for (size_t i = 0; i < m; i++) mu += x[i]; mu /= (double)m; for (size_t i = 0; i < m; i++) v += ((double)x[i] - mu) * ((double)x[i] - mu);
        dl[t] = step * sqrt(v / (double)m); if (!(dl[t] > 0)) die("tensor %d has zero spread", t);
        K[t] = malloc(m * 8); int64_t lo = INT64_MAX, hi = INT64_MIN;
        for (size_t i = 0; i < m; i++) { int64_t k = llround((double)x[i] / dl[t]); K[t][i] = k; if (k < lo) lo = k; if (k > hi) hi = k; }
        if (hi - lo >= 1 << 20) die("tensor %d: too many quantization levels", t);
        kmin[t] = (int32_t)lo; nsym[t] = (uint32_t)(hi - lo + 1); cnt[t] = calloc(nsym[t], 4);
        for (size_t i = 0; i < m; i++) cnt[t][K[t][i] - lo]++;
        fputc(1, f); fwrite(&dl[t], 8, 1, f); fwrite(&kmin[t], 4, 1, f); fwrite(&nsym[t], 4, 1, f); for (uint32_t j = 0; j < nsym[t]; j++) put_vu(f, cnt[t][j]);
    }
    long hbytes = ftell(f); Enc en; enc_init(&en, f); double bits = 0;
    for (int t = 0; t < nt; t++) {
        if (!T[t].q) continue;
        uint32_t *fq = malloc(nsym[t] * 4), *cu = malloc((nsym[t] + 1) * 4); norm_counts(cnt[t], nsym[t], fq, cu);
        for (size_t i = 0; i < T[t].n; i++) { uint32_t j = (uint32_t)(K[t][i] - kmin[t]); enc_sym(&en, cu[j], fq[j]); bits -= log2((double)fq[j] / TOT); }
        for (size_t i = 0; i < T[t].n; i++) w[T[t].off + i] = (float)((double)K[t][i] * dl[t]);      // the values the decoder will rebuild
        free(fq); free(cu);
    }
    enc_flush(&en); long tot = ftell(f); fclose(f);
    printf("weights: %zu parameters, step %.4f sigma: headers %ld bytes, symbols %llu bytes (model cost %.0f), total %ld bytes (%.3f bits/param)\n",
           n, step, hbytes, (unsigned long long)en.nout, bits / 8, tot, 8.0 * tot / n);
    if (qout) write_gkm(qout, hd, w, n);
}
static void weights_decode(const char *in, const char *out) {
    FILE *f = fopen(in, "rb"); if (!f) die("cannot open %s", in); char mg[4]; int hd[7];
    if (fread(mg, 1, 4, f) != 4 || memcmp(mg, "GKW1", 4) || fread(hd, 4, 7, f) != 7) die("bad weights file");
    if (hd[1] > MAXL || hd[5] > MAXE) die("unsupported model shape");
    Tens T[8 + 6 * MAXL]; int nt = tens_list(hd, T); size_t n = T[nt - 1].off + T[nt - 1].n; float *w = malloc(n * 4);
    double *dl = calloc(nt, 8); int32_t *kmin = calloc(nt, 4); uint32_t *nsym = calloc(nt, 4), **cnt = calloc(nt, sizeof *cnt);
    for (int t = 0; t < nt; t++) {
        int kind = fgetc(f);
        if (kind == 0) { if (T[t].q) die("bad weights file"); if (fread(w + T[t].off, 4, T[t].n, f) != T[t].n) die("weights file too short"); continue; }
        if (kind != 1 || !T[t].q) die("bad weights file");
        if (fread(&dl[t], 8, 1, f) != 1 || fread(&kmin[t], 4, 1, f) != 1 || fread(&nsym[t], 4, 1, f) != 1 || nsym[t] == 0 || nsym[t] > 1u << 20) die("bad weights file");
        cnt[t] = malloc(nsym[t] * 4); for (uint32_t j = 0; j < nsym[t]; j++) cnt[t][j] = (uint32_t)get_vu(f);
    }
    Dec de; dec_init(&de, f);
    for (int t = 0; t < nt; t++) {
        if (!T[t].q) continue;
        uint32_t *fq = malloc(nsym[t] * 4), *cu = malloc((nsym[t] + 1) * 4); norm_counts(cnt[t], nsym[t], fq, cu);
        for (size_t i = 0; i < T[t].n; i++) {
            uint32_t v = dec_target(&de), lo = 0, hi = nsym[t];          // largest j with cu[j] <= v
            while (hi - lo > 1) { uint32_t m = (lo + hi) / 2; if (cu[m] <= v) lo = m; else hi = m; }
            dec_consume(&de, cu[lo], fq[lo]); w[T[t].off + i] = (float)((double)((int64_t)lo + kmin[t]) * dl[t]);
        }
        free(fq); free(cu);
    }
    fclose(f); write_gkm(out, hd, w, n); printf("weights: %zu parameters rebuilt into %s\n", n, out);
}
static void selftest(void) {
    volatile float a = 1.0f + 0x1p-12f, b = 1.0f + 0x1p-12f, c = -(1.0f + 0x1p-11f); float r = a * b + c;
    printf("fma check: %s\n", r == 0.0f ? "separate multiply and add: ok" : "FUSED - rebuild with -ffp-contract=off");
    double e3 = 0; for (long i = 0; i < 2000000; i++) { double x = 1.0e8 * (double)i / 2000000.0 + 0.123 * i; double s, cc; d_sincos(x, &s, &cc); double y = fabs(s - sin(x)) + fabs(cc - cos(x)); if (y > e3) e3 = y; }
    printf("sincos max abs error up to 1e8: %.2e\n", e3);
}

int main(int argc, char **argv) {
    _mm_setcsr(0x1F80);
    if (argc < 2) die("usage: gk2 t | p model seq A N S B [-x pv].. [-o cost.u16] | e model seq A N S B out.gk2 [-x pv].. | d model in.gk2 out.u8 [-x pv]..");
    char mode = argv[1][0];
    if (mode == 't') { selftest(); return 0; }
    if (mode == 'W') { if (argc < 5) die("usage: gk2 W model.bin STEP out.gkw [model_q.bin]"); weights_encode(argv[2], atof(argv[3]), argv[4], argc > 5 ? argv[5] : NULL); return 0; }
    if (mode == 'w') { if (argc != 4) die("usage: gk2 w in.gkw model_q.bin"); weights_decode(argv[2], argv[3]); return 0; }
    Model M; Experts X; memset(&X, 0, sizeof X); const char *ocost = NULL, *ofreq = NULL; int ai;
    if (mode == 'J') {   // J out.gk2 A N S B G nseg prefix: header + segment lengths + segments prefix.%06d
        if (argc != 10) die("usage: gk2 J out.gk2 A N S B G nseg prefix");
        uint64_t h[6] = {(uint64_t)atol(argv[3]), (uint64_t)atol(argv[4]), (uint64_t)atol(argv[5]), (uint64_t)atol(argv[6]), (uint64_t)atol(argv[7]), (uint64_t)atol(argv[8])};
        long ns = (long)h[5]; uint64_t *len = calloc(ns, 8); char nm[4096];
        for (long k = 0; k < ns; k++) { snprintf(nm, sizeof nm, "%s.%06ld", argv[9], k); FILE *g = fopen(nm, "rb"); if (!g) die("missing segment %s", nm); fseek(g, 0, SEEK_END); len[k] = (uint64_t)ftell(g); fclose(g); }
        FILE *o = fopen(argv[2], "wb"); if (!o) die("cannot write %s", argv[2]);
        fwrite("GK2T", 1, 4, o); fwrite(h, 8, 6, o); fwrite(len, 8, ns, o); uint64_t tot = 0; char *buf = malloc(1 << 20);
        for (long k = 0; k < ns; k++) { snprintf(nm, sizeof nm, "%s.%06ld", argv[9], k); FILE *g = fopen(nm, "rb"); size_t r; while ((r = fread(buf, 1, 1 << 20, g)) > 0) fwrite(buf, 1, r, o); fclose(g); tot += len[k]; }
        fclose(o); printf("joined %ld segments: %llu bytes of streams + %ld header\n", ns, (unsigned long long)tot, 52 + 8 * ns); return 0;
    }
    long G = 0, kw = 0, nkw = 1; const char *eout = NULL;
    if (mode == 'p' || mode == 'e') { if (argc < (mode == 'p' ? 8 : 9)) die("too few arguments"); ai = mode == 'p' ? 8 : 9; }
    else if (mode == 'E') { if (argc < 10) die("usage: gk2 E model seq A N S B G prefix [-k K -K NK] -x pv"); G = atol(argv[8]); eout = argv[9]; ai = 10; }
    else if (mode == 'd') { if (argc < 5) die("too few arguments"); ai = 5; }
    else if (mode == 'D') { if (argc < 11) die("usage: gk2 D model prefix A N S B G nseg out.u8 [-v BUTCE] [-c orig] [-n STEPS]"); ai = 11; }
    else die("unknown mode");
    model_load(&M, argv[2]);
    for (; ai < argc; ai++) {
        if (!strcmp(argv[ai], "-x") && ai + 1 < argc) { long b; X.pv[X.ne] = map_file(argv[++ai], &b); X.len[X.ne++] = b / 8; }
        else if (!strcmp(argv[ai], "-v") && ai + 1 < argc) { X.live = argv[++ai]; X.ne++; }
        else if (!strcmp(argv[ai], "-o") && ai + 1 < argc) ocost = argv[++ai];
        else if (!strcmp(argv[ai], "-F") && ai + 1 < argc) ofreq = argv[++ai];
        else if (!strcmp(argv[ai], "-k") && ai + 1 < argc) kw = atol(argv[++ai]);
        else if (!strcmp(argv[ai], "-n") && ai + 1 < argc) RUN_STEPS = atol(argv[++ai]);
        else if (!strcmp(argv[ai], "-c") && ai + 1 < argc) { long b; RUN_ORIG = map_file(argv[++ai], &b); }
        else if (!strcmp(argv[ai], "-K") && ai + 1 < argc) nkw = atol(argv[++ai]);
        else die("unknown argument %s", argv[ai]);
    }
    if (X.ne != M.ne) die("model expects %d expert file(s), got %d", M.ne, X.ne);
    fprintf(stderr, "model: d %d, layers %d, heads %d, ctx %d, experts %d, %zu parameters; threads %d\n", M.d, M.L, M.H, M.ctx, M.ne, M.nparam, omp_get_max_threads());
    double secs;
    if (RUN_STEPS > 0 && mode != 'p' && mode != 'd' && mode != 'D') die("-n is only for timing (modes p, d and D)");
    if (mode == 'E') {   // encode segments k = kw, kw + nkw, ... into prefix.%06d (join with J)
        if (X.live) die("E needs the expert dump (-x), not live VisionC");
        long A = atol(argv[4]), N = atol(argv[5]); int S = atoi(argv[6]), B = atoi(argv[7]);
        uint8_t *seq = map_seq(argv[3], A, N);
        long Ls = (N + S - 1) / S, ns = (Ls + G - 1) / G; double bits = 0, t0 = now(); uint64_t bytes = 0; char nm[4096];
        for (long k = kw; k < ns; k += nkw) {
            snprintf(nm, sizeof nm, "%s.%06ld", eout, k); FILE *g = fopen(nm, "wb"); if (!g) die("cannot write %s", nm);
            uint64_t nb; double b = run_seg(&M, &X, seq, A, N, S, B, G, k, g, &nb); fclose(g); bits += b; bytes += nb;
            fprintf(stderr, "segment %ld / %ld: %llu bytes, %.1f bytes model cost, %.0f s so far\n", k, ns, (unsigned long long)nb, b / 8, now() - t0);
        }
        printf("E: segments %ld..%ld step %ld of %ld (G %ld steps): streams %llu bytes, model cost %.1f bytes, %.1f s\n", kw, ns - 1, nkw, ns, G, (unsigned long long)bytes, bits / 8, now() - t0);
        return 0;
    }
    if (mode == 'p' || mode == 'e') {
        long A = atol(argv[4]), N = atol(argv[5]); int S = atoi(argv[6]), B = atoi(argv[7]);
        uint8_t *seq = map_seq(argv[3], A, N);       // indexed by genome position (only [A, A+N) is ever touched)
        if (mode == 'p') {
            if (ofreq) RUN_FQ = calloc((size_t)N * 4, 4);
            uint16_t *cost = ocost ? malloc(2 * N) : NULL; double bits = run('p', &M, &X, seq, A, N, S, B, NULL, NULL, cost, &secs, 0, NULL, NULL);
            if (ofreq) { FILE *f = fopen(ofreq, "wb"); if (!f) die("cannot write %s", ofreq); fwrite(RUN_FQ, 16, N, f); fclose(f); }
            long nd = prefix_bases(N, S);
            printf("bases [%ld, %ld)%s S %d B %d: %ld bases, %.6f bit/base, %.1f bytes, %.1f s, %.1f bases/s, VisionC %.1f%% of the time\n", A, A + N,
                   nd < N ? " (prefix of every stream)" : "", S, B, nd, bits / nd, bits / 8, secs, nd / secs, 100 * RUN_VC / secs);
            if (ocost) { FILE *f = fopen(ocost, "wb"); fwrite(cost, 2, N, f); fclose(f); }
        } else {
            FILE *f = fopen(argv[8], "wb"); if (!f) die("cannot write %s", argv[8]);
            uint64_t h[4] = {(uint64_t)A, (uint64_t)N, (uint64_t)S, (uint64_t)B}; fwrite("GK2S", 1, 4, f); fwrite(h, 8, 4, f);
            Enc en; enc_init(&en, f); double bits = run('e', &M, &X, seq, A, N, S, B, &en, NULL, NULL, &secs, 0, NULL, NULL); enc_flush(&en); fclose(f);
            printf("encoded %ld bases S %d B %d: stream %llu bytes (+36 header), model cost %.1f bytes, %.6f bit/base, %.1f s\n", N, S, B, (unsigned long long)en.nout, bits / 8, 8.0 * en.nout / N, secs);
        }
    } else if (mode == 'D') {      // decode from segment files as they arrive; same arithmetic as d on the joined file
        long A = atol(argv[4]), N = atol(argv[5]); int S = atoi(argv[6]), B = atoi(argv[7]); long Gd = atol(argv[8]), ns = atol(argv[9]);
        long Ls = (N + S - 1) / S; if (Gd <= 0 || ns != (Ls + Gd - 1) / Gd) die("segment count does not match N, S, G");
        SEG_PREFIX = argv[3];
        uint8_t *buf = calloc(N ? N : 1, 1), *seq = buf - A; Dec de;
        run('d', &M, &X, seq, A, N, S, B, NULL, &de, NULL, &secs, Gd, NULL, NULL); if (SEG_F) fclose(SEG_F);
        long nd = prefix_bases(N, S);
        if (!RUN_STEPS || RUN_STEPS >= Ls) { FILE *o = fopen(argv[10], "wb"); if (!o) die("cannot write %s", argv[10]); fwrite(buf, 1, N, o); fclose(o); }
        printf("decoded %ld bases from %ld segment files (genome [%ld, %ld)%s) S %d B %d G %ld in %.1f s, %.1f bases/s, VisionC %.1f%% of the time\n", nd, ns, A, A + N,
               nd < N ? ", prefix of every stream" : "", S, B, Gd, secs, nd / secs, 100 * RUN_VC / secs);
        if (RUN_ORIG) printf("compared with the original: %ld bases, %ld mismatches%s\n", RUN_CHECKED, RUN_BAD, RUN_BAD ? "  ** FAILED **" : "  OK");
    } else {
        FILE *f = fopen(argv[3], "rb"); if (!f) die("cannot open %s", argv[3]);
        char mg[4]; uint64_t h[6] = {0}; if (fread(mg, 1, 4, f) != 4) die("bad stream file");
        uint64_t *off = NULL; long Gd = 0;
        if (!memcmp(mg, "GK2S", 4)) { if (fread(h, 8, 4, f) != 4) die("bad stream file"); }
        else if (!memcmp(mg, "GK2T", 4)) {      // segmented: header, segment lengths, segments
            if (fread(h, 8, 6, f) != 6) die("bad stream file");
            long ns = (long)h[5]; uint64_t *len = calloc(ns, 8); if (fread(len, 8, ns, f) != (size_t)ns) die("bad segment table");
            off = calloc(ns, 8); off[0] = 4 + 48 + 8 * (uint64_t)ns; for (long k = 1; k < ns; k++) off[k] = off[k - 1] + len[k - 1]; Gd = (long)h[4];
        } else die("bad stream file");
        long A = (long)h[0], N = (long)h[1]; int S = (int)h[2], B = (int)h[3];
        uint8_t *buf = calloc(N ? N : 1, 1), *seq = buf - A; Dec de; if (!Gd) dec_init(&de, f);
        run('d', &M, &X, seq, A, N, S, B, NULL, &de, NULL, &secs, Gd, f, off); fclose(f);
        long Ls = (N + S - 1) / S, nd = prefix_bases(N, S);
        if (!RUN_STEPS || RUN_STEPS >= Ls) { FILE *o = fopen(argv[4], "wb"); if (!o) die("cannot write %s", argv[4]); fwrite(buf, 1, N, o); fclose(o); }
        printf("decoded %ld bases (genome [%ld, %ld)%s) S %d B %d in %.1f s, %.1f bases/s, VisionC %.1f%% of the time\n", nd, A, A + N,
               nd < N ? ", prefix of every stream" : "", S, B, secs, nd / secs, 100 * RUN_VC / secs);
        if (RUN_ORIG) printf("compared with the original: %ld bases, %ld mismatches%s\n", RUN_CHECKED, RUN_BAD, RUN_BAD ? "  ** FAILED **" : "  OK");
    }
    return 0;
}
