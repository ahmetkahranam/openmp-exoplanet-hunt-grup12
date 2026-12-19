/* bls_seri.c — TESS ışık eğrilerinde Box Least Squares (BLS) ile geçiş araması.
 * Seri referans sürüm. Kovács, Zucker & Mazeh (2002) yöntemi; faz katlama + binleme.
 *
 * Her yıldız için:
 *   1. Detrend: kayan medyan (pencere W gün) ile normalize, yukarı aykırı noktaları (parlama) at.
 *   2. (isteğe bağlı) Önceden binleme: ardışık noktaları --onbin dakikalık kutularda ortala.
 *   3. BLS: geometrik frekans ızgarası × süre ızgarası × faz (başlangıç kutusu) ızgarası.
 *      Her periyot için en büyük sinyal kalıntısı SR(P) bulunur; SR dizisinin argmax'ı en iyi aday.
 *   4. SDE = (SR_max - ort(SR)) / std(SR) ve aday özellikleri (derinlik, S/N, tek/çift derinlik,
 *      ikincil tutulma derinliği, gözlenen geçiş sayısı).
 *
 * Paralelleştirilecek yerler "TODO(OpenMP)" ile işaretlidir.
 *
 * Derleme : make
 * Çalıştırma:
 *   ./bls_seri -i test.lcb -o adaylar_seri.csv                 (tek koşu, süre yazar)
 *   ./bls_seri -i test.lcb -o adaylar.csv --olc                (bench.h: 1 ısınma + 5 tekrar, CSV'ye kayıt)
 *   ./bls_seri -i test.lcb -o adaylar.csv --ref adaylar_seri.csv   (referansla karşılaştır)
 */
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include "bench.h"

#ifndef YONTEM_ADI
#define YONTEM_ADI "seri"
#endif

/* ------------------------------------------------------------------ iç döngü ayarları
 * Derleme bayraklarıyla seçilir, ör. -DSTRATEJI=5 -DIC_CHUNK=16. Strateji listesi hepsini_isle'nin
 * üstünde; 5: yalnız iç döngü (Z2). Aşağıdaki kod hepsini_isle'den önce geldiği için STRATEJI'nin
 * varsayılanı burada da tanımlanır.
 * IC_CHUNK     strateji 5: periyot döngüsünün dynamic chunk boyu
 * IC_BLOK      strateji 4: bir tamponla işlenen periyot bloğu
 * IC_GOREV     strateji 4: yıldız başına taskloop görevi = IC_GOREV × thread sayısı
 * PAR_DETREND  1: strateji 4 ve 5'te detrend de paralel (İ4)
 * SIMD         1: katlama ve kutu taraması vektörleşecek biçimde (İ1)
 */
#ifndef STRATEJI
#define STRATEJI 4
#endif
#ifndef IC_CHUNK
#define IC_CHUNK 16
#endif
#ifndef IC_BLOK
#define IC_BLOK 64
#endif
#ifndef IC_GOREV
#define IC_GOREV 4
#endif
#ifndef PAR_DETREND
#define PAR_DETREND 0
#endif
#define PARALEL_DETREND (PAR_DETREND && (STRATEJI == 4 || STRATEJI == 5))
#define DT_BLOK 512             /* İ4: bir görevin işlediği nokta sayısı */
#ifndef SIMD
#define SIMD 0
#endif

/* ------------------------------------------------------------------ veri yapıları */
typedef struct {
    int64_t tic;
    int32_t sektor, n;
    double *t;      /* BTJD, gün */
    float *f;       /* normalize akı */
} Yildiz;

#define MAX_SURE 16
#define SPEKTRUM_YARIM 250      /* spektrum düzeltme penceresi: ±250 frekans */
#define SPEKTRUM_ADIM 16        /* medyan her 16 frekansta bir hesaplanır */
typedef struct {
    double pmin, pmax;          /* gün */
    double kutu_gun;            /* faz kutusu genişliği (gün) */
    double detrend_gun;         /* kayan medyan penceresi (gün) */
    double onbin_gun;           /* 0: önceden binleme yok */
    double qmax;                /* en büyük süre / periyot oranı */
    int nsure;
    int kutu_sure[MAX_SURE];    /* süreler, kutu sayısı olarak */
} Ayar;

typedef struct {
    int64_t tic;
    int sektor, n, n_kullanilan, n_periyot, n_gecis;
    double periyot, t0, sure_saat, derinlik_ppm, snr, sde, sr;
    double derinlik_tek_ppm, derinlik_cift_ppm, ikincil_ppm;
} Aday;

/* ------------------------------------------------------------------ paket okuma */
static Yildiz *paket_oku(const char *yol, int *m_out)
{
    FILE *fp = fopen(yol, "rb");
    if (!fp) { perror(yol); exit(1); }
    char sihir[8]; uint32_t m, rez;
    if (fread(sihir, 1, 8, fp) != 8 || memcmp(sihir, "TESSLCB1", 8) != 0) {
        fprintf(stderr, "%s: TESSLCB1 paketi değil\n", yol); exit(1);
    }
    if (fread(&m, 4, 1, fp) != 1 || fread(&rez, 4, 1, fp) != 1) { fprintf(stderr, "başlık okunamadı\n"); exit(1); }
    Yildiz *y = calloc(m, sizeof *y);
    for (uint32_t k = 0; k < m; k++) {
        if (fread(&y[k].tic, 8, 1, fp) != 1 || fread(&y[k].sektor, 4, 1, fp) != 1 ||
            fread(&y[k].n, 4, 1, fp) != 1) { fprintf(stderr, "yıldız %u başlığı okunamadı\n", k); exit(1); }
        y[k].t = malloc((size_t)y[k].n * sizeof(double));
        y[k].f = malloc((size_t)y[k].n * sizeof(float));
        if (fread(y[k].t, sizeof(double), y[k].n, fp) != (size_t)y[k].n ||
            fread(y[k].f, sizeof(float), y[k].n, fp) != (size_t)y[k].n) {
            fprintf(stderr, "yıldız %u verisi eksik\n", k); exit(1);
        }
    }
    fclose(fp);
    *m_out = (int)m;
    return y;
}

/* ------------------------------------------------------------------ detrend */
static float secim(float *a, int n, int k)   /* quickselect: a[] karışır, k. küçük eleman */
{
    int lo = 0, hi = n - 1;
    while (lo < hi) {
        float p = a[(lo + hi) / 2];
        int i = lo, j = hi;
        while (i <= j) {
            while (a[i] < p) i++;
            while (a[j] > p) j--;
            if (i <= j) { float s = a[i]; a[i] = a[j]; a[j] = s; i++; j--; }
        }
        if (k <= j) hi = j; else if (k >= i) lo = i; else return a[k];
    }
    return a[k];
}

static double secim_d(double *a, int n, int k)   /* secim()'in double sürümü */
{
    int lo = 0, hi = n - 1;
    while (lo < hi) {
        double p = a[(lo + hi) / 2];
        int i = lo, j = hi;
        while (i <= j) {
            while (a[i] < p) i++;
            while (a[j] > p) j--;
            if (i <= j) { double s = a[i]; a[i] = a[j]; a[j] = s; i++; j--; }
        }
        if (k <= j) hi = j; else if (k >= i) lo = i; else return a[k];
    }
    return a[k];
}

#if PARALEL_DETREND
/* İ4: t[] artan sırada. Seri koddaki iki işaretçinin (lo, hi) bir bloğun ilk noktasındaki
 * değeri ikili aramayla bulunur; blok içinde seri koddaki gibi ilerler. */
static int alt_sinir(const double *t, int n, double v)      /* t[j] >= v olan ilk j */
{
    int lo = 0, hi = n;
    while (lo < hi) { int o = lo + (hi - lo) / 2; if (t[o] < v) lo = o + 1; else hi = o; }
    return lo;
}

static int ust_sinir(const double *t, int n, double v)      /* t[j] > v olan ilk j */
{
    int lo = 0, hi = n;
    while (lo < hi) { int o = lo + (hi - lo) / 2; if (t[o] <= v) lo = o + 1; else hi = o; }
    return lo;
}

/* [i0, i1) noktalarının kayan medyanla normalize değerini v[]'ye yazar; işlemler seri döngüyle aynı. */
static void detrend_blok(const Yildiz *y, double W, float *v, int i0, int i1)
{
    const int n = y->n;
    int lo = alt_sinir(y->t, n, y->t[i0] - 0.5 * W);
    int hi = ust_sinir(y->t, n, y->t[i0] + 0.5 * W);
    int son = ust_sinir(y->t, n, y->t[i1 - 1] + 0.5 * W);   /* bloğun en geniş pencere sınırı */
    float *tampon = malloc((size_t)(son - lo) * sizeof(float));
    for (int i = i0; i < i1; i++) {
        while (y->t[lo] < y->t[i] - 0.5 * W) lo++;
        while (hi < n && y->t[hi] <= y->t[i] + 0.5 * W) hi++;
        int w = hi - lo;
        memcpy(tampon, y->f + lo, (size_t)w * sizeof(float));
        float med = secim(tampon, w, w / 2);
        v[i] = y->f[i] / med - 1.0f;
    }
    free(tampon);
}
#endif

/* Kayan medyanla normalize eder, parlamaları atar, ortalamayı sıfırlar.
 * Çıktı: tt[], x[] (en çok n eleman), dönüş: kalan nokta sayısı. */
static int detrend(const Yildiz *y, double W, double *tt, float *x)
{
    int n = y->n, m = 0;
    float *tampon = malloc((size_t)n * sizeof(float));
#if PARALEL_DETREND
    /* İ4: önce her noktanın değeri bloklar hâlinde paralel hesaplanır, sonra sıkıştırma (m++)
     * sırayla yapılır. Sıkıştırma ve aşağıdaki MAD adımı O(n); medyanlar O(n × pencere). */
    float *v = malloc((size_t)n * sizeof(float));
    const unsigned nblok = (unsigned)((n + DT_BLOK - 1) / DT_BLOK);   /* unsigned: Clang taskloop uyarısı */
#if STRATEJI == 5
    #pragma omp parallel for schedule(dynamic, 1)
#else
    #pragma omp taskloop num_tasks(IC_GOREV * omp_get_num_threads())
#endif
    for (unsigned b = 0; b < nblok; b++) {
        const int i0 = (int)b * DT_BLOK;
        detrend_blok(y, W, v, i0, i0 + DT_BLOK < n ? i0 + DT_BLOK : n);
    }
    for (int i = 0; i < n; i++)
        if (isfinite(v[i])) { tt[m] = y->t[i]; x[m] = v[i]; m++; }
    free(v);
#else
    int lo = 0, hi = 0;
    for (int i = 0; i < n; i++) {
        while (y->t[lo] < y->t[i] - 0.5 * W) lo++;
        while (hi < n && y->t[hi] <= y->t[i] + 0.5 * W) hi++;
        int w = hi - lo;
        memcpy(tampon, y->f + lo, (size_t)w * sizeof(float));
        float med = secim(tampon, w, w / 2);
        float v = y->f[i] / med - 1.0f;
        if (isfinite(v)) { tt[m] = y->t[i]; x[m] = v; m++; }
    }
#endif
    /* Yukarı yönlü aykırı değerler (parlama): 4 × 1,4826 × MAD üstü atılır. */
    for (int i = 0; i < m; i++) tampon[i] = fabsf(x[i]);
    float sig = 1.4826f * secim(tampon, m, m / 2);
    int k = 0;
    double toplam = 0.0;
    for (int i = 0; i < m; i++)
        if (x[i] < 4.0f * sig) { tt[k] = tt[i]; x[k] = x[i]; toplam += x[i]; k++; }
    float ort = (float)(toplam / k);
    for (int i = 0; i < k; i++) x[i] -= ort;
    free(tampon);
    return k;
}

/* Ardışık noktaları genişliği b gün olan zaman kutularında ortalar (yerinde). */
static int onbin(double *tt, float *x, int m, double b)
{
    int k = 0, i = 0;
    while (i < m) {
        double bas = tt[i], st = 0.0, sx = 0.0;
        int c = 0;
        while (i < m && tt[i] < bas + b) { st += tt[i]; sx += x[i]; c++; i++; }
        tt[k] = st / c; x[k] = (float)(sx / c); k++;
    }
    return k;
}

/* ------------------------------------------------------------------ BLS çekirdeği */
typedef struct { double *S, *C; int *B; } Tampon;  /* katlanmış kutular + önek toplamları; B: İ1 kutu indeksleri */

/* Katlama tamponu ayırır: S ve C nkutu, B (yalnız SIMD sürümünde) m elemanlı. */
static Tampon tampon_ayir(int nkutu, int m)
{
    Tampon t = { malloc((size_t)nkutu * sizeof(double)), malloc((size_t)nkutu * sizeof(double)),
                 SIMD ? malloc((size_t)m * sizeof(int)) : NULL };
    if (!t.S || !t.C || (SIMD && !t.B)) { perror("malloc"); exit(1); }
    return t;
}

static void tampon_birak(Tampon *t) { free(t->S); free(t->C); free(t->B); }

/* Frekans ızgarası: f_k = fmin * (1 + eps)^k, eps = kutu / (2 T). Faz kayması tüm taban
 * boyunca yarım kutuyu geçmez. Her f_k doğrudan k'dan hesaplanır (bağımlılık yok). */
static int izgara(const Ayar *a, double taban, double *fmin, double *lnadim)
{
    double pmax = a->pmax < 0.5 * taban ? a->pmax : 0.5 * taban;
    *fmin = 1.0 / pmax;
    *lnadim = log1p(0.5 * a->kutu_gun / taban);
    return (int)floor(log((1.0 / a->pmin) / *fmin) / *lnadim) + 1;
}

/* Tek periyot için BLS: en iyi güç (s^2 / (r (N - r))), başlangıç kutusu ve süre indeksi. */
static double bls_periyot(const double *tt, const float *x, int m, double P, const Ayar *a,
                          Tampon *tb, int *j_en, int *d_en, double *s_en, double *r_en)
{
    const double f = 1.0 / P, nbf = P / a->kutu_gun, t_ref = tt[0];
    const int nb = (int)ceil(nbf);
    const int kmax = a->kutu_sure[a->nsure - 1];
    double *S = tb->S, *C = tb->C;
    memset(S, 0, (size_t)(nb + kmax + 1) * sizeof(double));
    memset(C, 0, (size_t)(nb + kmax + 1) * sizeof(double));

    /* Katlama: her nokta bir faz kutusuna eklenir.
     * TODO(OpenMP) [simd]: faz/kutu indeksini ayrı bir döngüde #pragma omp simd ile hesaplayın;
     * saçılımlı toplama (S[b] += ...) ayrı döngüde kalsın. */
    for (int i = 0; i < m; i++) {
        double u = (tt[i] - t_ref) * f;
        u -= floor(u);
        int b = (int)(u * nbf);
        if (b >= nb) b = nb - 1;
        S[b + 1] += x[i];
        C[b + 1] += 1.0;
    }
    /* Halka sarması için ilk kmax kutuyu sona kopyala, sonra önek toplamı al. */
    for (int b = 0; b < kmax; b++) { S[nb + 1 + b] = S[1 + b]; C[nb + 1 + b] = C[1 + b]; }
    for (int b = 1; b <= nb + kmax; b++) { S[b] += S[b - 1]; C[b] += C[b - 1]; }

    const double N = (double)m;
    double en = 0.0;
    *j_en = -1;
    for (int d = 0; d < a->nsure; d++) {
        int k = a->kutu_sure[d];
        if (k > a->qmax * nb) break;
        /* TODO(OpenMP) [simd]: bu iç döngü dallanmasız yazılırsa vektörleşir (max indirgemesi). */
        for (int j = 0; j < nb; j++) {
            double s = S[j + k] - S[j], r = C[j + k] - C[j];
            if (s < 0.0 && r >= 3.0 && r < N) {
                double q = r * (N - r);              /* bölme yalnız iyileşmede */
                if (s * s > en * q) { en = s * s / q; *j_en = j; *d_en = d; *s_en = s; *r_en = r; }
            }
        }
    }
    return en;
}

#if SIMD
/* İ1: bls_periyot'taki katlamanın iki döngüye ayrılmış hâli: kutu indeksi (vektörleşir) ve
 * saçılımlı toplama (iki nokta aynı kutuya düşebildiği için vektörleşmez). Dönüş: kutu sayısı nb. */
static int katla(const double *tt, const float *x, int m, double P, const Ayar *a, Tampon *tb)
{
    const double f = 1.0 / P, nbf = P / a->kutu_gun, t_ref = tt[0];
    const int nb = (int)ceil(nbf);
    const int kmax = a->kutu_sure[a->nsure - 1];
    double *S = tb->S, *C = tb->C;
    int *B = tb->B;
    memset(S, 0, (size_t)(nb + kmax + 1) * sizeof(double));
    memset(C, 0, (size_t)(nb + kmax + 1) * sizeof(double));

    #pragma omp simd
    for (int i = 0; i < m; i++) {
        double u = (tt[i] - t_ref) * f;
        u -= floor(u);
        int b = (int)(u * nbf);
        B[i] = b < nb ? b : nb - 1;
    }
    for (int i = 0; i < m; i++) {
        S[B[i] + 1] += x[i];
        C[B[i] + 1] += 1.0;
    }
    /* Halka sarması için ilk kmax kutuyu sona kopyala, sonra önek toplamı al. */
    for (int b = 0; b < kmax; b++) { S[nb + 1 + b] = S[1 + b]; C[nb + 1 + b] = C[1 + b]; }
    for (int b = 1; b <= nb + kmax; b++) { S[b] += S[b - 1]; C[b] += C[b - 1]; }
    return nb;
}

/* İ1: bls_periyot'un yalnız gücü döndüren, dallanmasız (vektörleşen) sürümü. Konum (j, d)
 * yalnız en iyi periyotta gerekir ve orada bls_periyot ile bulunur. */
static double bls_guc(const double *tt, const float *x, int m, double P, const Ayar *a, Tampon *tb)
{
    const int nb = katla(tt, x, m, P, a, tb);
    const double *S = tb->S, *C = tb->C;
    const double N = (double)m;
    double en = 0.0;
    for (int d = 0; d < a->nsure; d++) {
        const int k = a->kutu_sure[d];
        if (k > a->qmax * nb) break;
        #pragma omp simd reduction(max:en)
        for (int j = 0; j < nb; j++) {
            double s = S[j + k] - S[j], r = C[j + k] - C[j];
            int gecerli = (s < 0.0) & (r >= 3.0) & (r < N);
            double q = gecerli ? r * (N - r) : 1.0;
            double g = gecerli ? s * s / q : 0.0;
            en = fmax(en, g);                    /* fmax: Clang max indirgemesini böyle tanır */
        }
    }
    return en;
}
#endif

/* Spektrumun tek değeri SR(P)^2: periyot taramasında konum bilgisi gerekmez. */
static double periyot_gucu(const double *tt, const float *x, int m, double P, const Ayar *a, Tampon *tb)
{
#if SIMD
    return bls_guc(tt, x, m, P, a, tb);
#else
    int j, d; double s, r;
    return bls_periyot(tt, x, m, P, a, tb, &j, &d, &s, &r);
#endif
}

/* Bulunan en iyi (P, t0, süre) için aday özelliklerini hesaplar. */
static void ozellikler(const double *tt, const float *x, int m, Aday *c)
{
    const double P = c->periyot, yarim = 0.5 * c->sure_saat / 24.0;
    double sic = 0, sdis = 0, sdis2 = 0, stek = 0, scift = 0, s2 = 0;
    int nic = 0, ndis = 0, ntek = 0, ncift = 0, n2 = 0;
    int nep = (int)((tt[m - 1] - c->t0) / P) + 3;
    char *gor = calloc((size_t)nep + 2, 1);
    for (int i = 0; i < m; i++) {
        double dt = tt[i] - c->t0 + 0.5 * P;
        double ep = floor(dt / P);
        double ph = dt - ep * P - 0.5 * P;              /* geçiş merkezine uzaklık */
        if (fabs(ph) < yarim) {
            sic += x[i]; nic++;
            int e = (int)ep + 1;
            if (e >= 0 && e < nep + 2) gor[e] = 1;
            if (((long)ep) & 1) { stek += x[i]; ntek++; } else { scift += x[i]; ncift++; }
        } else {
            sdis += x[i]; sdis2 += (double)x[i] * x[i]; ndis++;
            if (fabs(fabs(ph) - 0.5 * P) < yarim) { s2 += x[i]; n2++; }
        }
    }
    double odis = ndis ? sdis / ndis : 0.0;
    double sig = ndis > 1 ? sqrt(fmax(sdis2 / ndis - odis * odis, 0.0)) : 1.0;
    double derin = nic ? odis - sic / nic : 0.0;
    c->derinlik_ppm = 1e6 * derin;
    c->snr = (nic && sig > 0) ? derin / sig * sqrt((double)nic) : 0.0;
    c->derinlik_tek_ppm = ntek ? 1e6 * (odis - stek / ntek) : NAN;
    c->derinlik_cift_ppm = ncift ? 1e6 * (odis - scift / ncift) : NAN;
    c->ikincil_ppm = n2 ? 1e6 * (odis - s2 / n2) : NAN;
    c->n_gecis = 0;
    for (int e = 0; e < nep + 2; e++) c->n_gecis += gor[e];
    free(gor);
}

/* q. medyan noktası: k = q × SPEKTRUM_ADIM çevresindeki ±SPEKTRUM_YARIM SR değerinin medyanı.
 * tp: en az 2 × SPEKTRUM_YARIM + 1 elemanlı, çağırana özel tampon. */
static double spektrum_medyan(const double *sr, int nf, int q, double *tp)
{
    int k = q * SPEKTRUM_ADIM;
    int lo = k - SPEKTRUM_YARIM < 0 ? 0 : k - SPEKTRUM_YARIM;
    int hi = k + SPEKTRUM_YARIM >= nf ? nf - 1 : k + SPEKTRUM_YARIM;
    memcpy(tp, sr + lo, (size_t)(hi - lo + 1) * sizeof(double));
    return secim_d(tp, hi - lo + 1, (hi - lo + 1) / 2);
}

/* Düzeltilmiş spektrum SR'(P_k): medyanlar doğrusal ara değerlenip SR'den çıkarılır. */
static double duzeltilmis(const double *sr, const double *med, int na, int k)
{
    int q = k / SPEKTRUM_ADIM;
    double w = (double)(k - q * SPEKTRUM_ADIM) / SPEKTRUM_ADIM;
    return sr[k] - (q + 1 < na ? (1.0 - w) * med[q] + w * med[q + 1] : med[q]);
}

#if STRATEJI == 5
/* Z3: argmax için (değer, indeks) çifti; eşitlikte küçük indeks kazanır (seri kodla aynı kural). */
typedef struct { double v; int k; } EnIyi;

static inline EnIyi daha_iyi(EnIyi a, EnIyi b)
{
    return (a.v > b.v || (a.v == b.v && a.k < b.k)) ? a : b;
}

#pragma omp declare reduction(enbuyuk : EnIyi : omp_out = daha_iyi(omp_in, omp_out)) \
    initializer(omp_priv = (EnIyi){ -INFINITY, INT_MAX })
#endif

/* Tek yıldızın tüm işi: detrend + BLS + aday özellikleri. */
static void yildiz_ara(const Yildiz *y, const Ayar *a, Aday *c)
{
    double *tt = malloc((size_t)y->n * sizeof(double));
    float *x = malloc((size_t)y->n * sizeof(float));
    int m = detrend(y, a->detrend_gun, tt, x);
    if (a->onbin_gun > 0) m = onbin(tt, x, m, a->onbin_gun);

    memset(c, 0, sizeof *c);
    c->tic = y->tic; c->sektor = y->sektor; c->n = y->n; c->n_kullanilan = m;

    double taban = tt[m - 1] - tt[0], fmin, lnadim;
    int nf = izgara(a, taban, &fmin, &lnadim);
    int kmax = a->kutu_sure[a->nsure - 1];
    int nbmax = (int)ceil(1.0 / fmin / a->kutu_gun) + 1;
    double *sr = malloc((size_t)nf * sizeof(double));
    const int nkutu = nbmax + kmax + 2;
    Tampon tb = tampon_ayir(nkutu, m);      /* sıralı tarama ve en iyi periyodun son hesabı için */

    /* Spektrum düzeltme: SR(P) uzun periyotlara doğru yükselir (daha çok faz denemesi, daha az
     * geçiş). Her SPEKTRUM_ADIM frekansta bir, ±SPEKTRUM_YARIM komşunun medyanı alınır; aradaki
     * değerler doğrusal ara değerlenir ve SR'den çıkarılır. argmax ve SDE düzeltilmiş spektrumdan. */
    int na = (nf - 1) / SPEKTRUM_ADIM + 1;
    double *med = malloc((size_t)na * sizeof(double));
    double *srd = malloc((size_t)nf * sizeof(double));
    int k_en = 0;
    double top = 0.0, top2 = 0.0;

#if STRATEJI == 5
    /* Z2 + Z3: tek paralel bölge. Tamponlar thread başına bir kez, bölgenin içinde ayrılır. */
    EnIyi en = { -INFINITY, INT_MAX };
    #pragma omp parallel
    {
        Tampon t = tampon_ayir(nkutu, m);
        double *tp = malloc((2 * SPEKTRUM_YARIM + 1) * sizeof(double));

        /* Periyot maliyeti ~ m + 6 nb ve nb küçük k'da büyük: iterasyonlar eşit değil, dynamic. */
        #pragma omp for schedule(dynamic, IC_CHUNK)
        for (int k = 0; k < nf; k++) {
            double P = 1.0 / (fmin * exp(k * lnadim));
            sr[k] = sqrt(periyot_gucu(tt, x, m, P, a, &t));
        }
        /* omp for sonundaki örtük bariyer: medyanlar tüm spektrum bitince başlar. */
        #pragma omp for schedule(static)
        for (int q = 0; q < na; q++)
            med[q] = spektrum_medyan(sr, nf, q, tp);
        #pragma omp for schedule(static)
        for (int k = 0; k < nf; k++)
            srd[k] = duzeltilmis(sr, med, na, k);
        #pragma omp for schedule(static) reduction(+:top, top2) reduction(enbuyuk:en)
        for (int k = 0; k < nf; k++) {
            top += srd[k]; top2 += srd[k] * srd[k];
            if (srd[k] > en.v || (srd[k] == en.v && k < en.k)) { en.v = srd[k]; en.k = k; }
        }
        free(tp);
        tampon_birak(&t);
    }
    k_en = en.k;
#else
#if STRATEJI == 4
    /* Z4: periyot blokları taskloop ile boştaki thread'lere dağılır; her blok kendi tamponunu
     * ayırır. Görev sayısı sınırlı: libgomp 64 × thread'i aşan taskloop'u sırayla çalıştırır. */
    const unsigned nblok = (unsigned)((nf + IC_BLOK - 1) / IC_BLOK);  /* unsigned: Clang taskloop uyarısı */
    #pragma omp taskloop num_tasks(IC_GOREV * omp_get_num_threads())
    for (unsigned b = 0; b < nblok; b++) {
        Tampon t = tampon_ayir(nkutu, m);
        const int k0 = (int)b * IC_BLOK;
        const int son = k0 + IC_BLOK < nf ? k0 + IC_BLOK : nf;
        for (int k = k0; k < son; k++) {
            double P = 1.0 / (fmin * exp(k * lnadim));
            sr[k] = sqrt(periyot_gucu(tt, x, m, P, a, &t));
        }
        tampon_birak(&t);
    }
#else
    /* Strateji 0-3: yıldızlar zaten paralel, yıldızın içi sıralı. */
    for (int k = 0; k < nf; k++) {
        double P = 1.0 / (fmin * exp(k * lnadim));
        sr[k] = sqrt(periyot_gucu(tt, x, m, P, a, &tb));
    }
#endif
    /* Spektrum düzeltme ve argmax O(nf): periyot taramasının yanında ihmal edilebilir, sıralı. */
    {
        double *tp = malloc((2 * SPEKTRUM_YARIM + 1) * sizeof(double));
        for (int q = 0; q < na; q++)
            med[q] = spektrum_medyan(sr, nf, q, tp);
        free(tp);
    }
    for (int k = 0; k < nf; k++)
        srd[k] = duzeltilmis(sr, med, na, k);
    /* En iyi periyot = argmax SR (eşitlikte küçük k kazanır) ve SDE için ortalama/std. */
    for (int k = 0; k < nf; k++) {
        top += srd[k]; top2 += srd[k] * srd[k];
        if (srd[k] > srd[k_en]) k_en = k;
    }
#endif
    free(med);
    double ort = top / nf, std = sqrt(fmax(top2 / nf - ort * ort, 1e-30));

    double P = 1.0 / (fmin * exp(k_en * lnadim));
    int j, d = 0; double s, r;                       /* d: derleyici uyarısı için başlangıç değeri */
    bls_periyot(tt, x, m, P, a, &tb, &j, &d, &s, &r);
    if (j < 0) { j = 0; d = 0; }                     /* geçerli kutu yok (çok kısa eğri) */
    int kk = a->kutu_sure[d];
    c->periyot = P;
    c->sure_saat = kk * a->kutu_gun * 24.0;
    c->t0 = tt[0] + (j + 0.5 * kk) * a->kutu_gun;
    c->sr = sr[k_en];
    c->sde = (srd[k_en] - ort) / std;
    c->n_periyot = nf;
    ozellikler(tt, x, m, c);

    tampon_birak(&tb); free(sr); free(srd); free(tt); free(x);
}

/* ------------------------------------------------------------------ tüm paket */
typedef struct { const Yildiz *y; int m; const Ayar *a; Aday *c; } Is;

/* ------------------------------------------------------------------ dış paralellik ve LPT (Z1, İ2, Z4) */
typedef struct {
    int idx;
    double maliyet;
} IsSira;

static int is_sira_karsilastir(const void *a, const void *b)
{
    double ma = ((const IsSira *)a)->maliyet;
    double mb = ((const IsSira *)b)->maliyet;
    return (ma < mb) - (ma > mb); /* Azalan sıra: en maliyetli yıldız önce */
}

/* STRATEJI makrosu derleme bayrağı (-DSTRATEJI=...) ile seçilir:
 * 0: Dış döngü, static
 * 1: Dış döngü, dynamic,1
 * 2: Dış döngü, guided
 * 3: Dış döngü, LPT sıralaması + dynamic,1 (İ2)
 * 4: Hibrit (Z4) — yıldız başına task, periyotlar arası taskloop (varsayılan)
 */
#ifndef STRATEJI
#define STRATEJI 4
#endif

static void hepsini_isle(void *arg)
{
    Is *is = arg;
    int m = is->m;

#if STRATEJI == 0
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < m; k++)
        yildiz_ara(&is->y[k], is->a, &is->c[k]);

#elif STRATEJI == 1
    #pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < m; k++)
        yildiz_ara(&is->y[k], is->a, &is->c[k]);

#elif STRATEJI == 2
    #pragma omp parallel for schedule(guided)
    for (int k = 0; k < m; k++)
        yildiz_ara(&is->y[k], is->a, &is->c[k]);

#elif STRATEJI == 3
    IsSira *sira = malloc((size_t)m * sizeof(IsSira));
    if (!sira) { perror("malloc"); exit(1); }
    for (int k = 0; k < m; k++) {
        double T = (is->y[k].n > 1) ? (is->y[k].t[is->y[k].n - 1] - is->y[k].t[0]) : 1.0;
        sira[k].idx = k;
        sira[k].maliyet = (double)is->y[k].n * T;
    }
    qsort(sira, (size_t)m, sizeof(IsSira), is_sira_karsilastir);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < m; i++) {
        int k = sira[i].idx;
        yildiz_ara(&is->y[k], is->a, &is->c[k]);
    }
    free(sira);

#elif STRATEJI == 4
    /* Z4: G1, G2 ve G3'ün üçünde de çalışan tek strateji için iskelet.
     * LPT sırasıyla her yıldızı bir task olarak kuyruğa atar;
     * 2. kişi iç döngüye taskloop eklediğinde G2 ve G3'te boşta kalan
     * thread'ler uzun yıldızların periyotlarını paylaşır. */
    IsSira *sira = malloc((size_t)m * sizeof(IsSira));
    if (!sira) { perror("malloc"); exit(1); }
    for (int k = 0; k < m; k++) {
        double T = (is->y[k].n > 1) ? (is->y[k].t[is->y[k].n - 1] - is->y[k].t[0]) : 1.0;
        sira[k].idx = k;
        sira[k].maliyet = (double)is->y[k].n * T;
    }
    qsort(sira, (size_t)m, sizeof(IsSira), is_sira_karsilastir);

    #pragma omp parallel
    {
        #pragma omp single
        {
            for (int i = 0; i < m; i++) {
                int k = sira[i].idx;
                #pragma omp task firstprivate(k)
                yildiz_ara(&is->y[k], is->a, &is->c[k]);
            }
        }
    }
    free(sira);

#elif STRATEJI == 5
    /* Z2: yıldızlar sırayla işlenir; paralellik yildiz_ara içindeki periyot döngüsündedir. */
    for (int k = 0; k < m; k++)
        yildiz_ara(&is->y[k], is->a, &is->c[k]);
#endif
}
/* ------------------------------------------------------------------ çıktı ve karşılaştırma */
static void csv_yaz(const char *yol, const Aday *c, int m)
{
    FILE *fp = fopen(yol, "w");
    if (!fp) { perror(yol); exit(1); }
    fprintf(fp, "tic,sektor,n,n_kullanilan,n_periyot,periyot_g,t0_btjd,sure_saat,derinlik_ppm,snr,sde,sr,"
                "n_gecis,derinlik_tek_ppm,derinlik_cift_ppm,ikincil_ppm\n");
    for (int k = 0; k < m; k++)
        fprintf(fp, "%lld,%d,%d,%d,%d,%.7f,%.5f,%.2f,%.1f,%.2f,%.4f,%.9g,%d,%.1f,%.1f,%.1f\n",
                (long long)c[k].tic, c[k].sektor, c[k].n, c[k].n_kullanilan, c[k].n_periyot,
                c[k].periyot, c[k].t0, c[k].sure_saat, c[k].derinlik_ppm, c[k].snr, c[k].sde, c[k].sr,
                c[k].n_gecis, c[k].derinlik_tek_ppm, c[k].derinlik_cift_ppm, c[k].ikincil_ppm);
    fclose(fp);
}

/* Referans CSV ile karşılaştırma. Aynı yıldız için: periyot göreli farkı < 1e-6 ya da
 * (yakın eşitlik durumunda) SR göreli farkı < 1e-9; SDE mutlak farkı < 1e-3. */
static int ref_karsilastir(const char *yol, const Aday *c, int m)
{
    FILE *fp = fopen(yol, "r");
    if (!fp) { perror(yol); return 0; }
    char satir[1024];
    if (!fgets(satir, sizeof satir, fp)) { fclose(fp); return 0; }
    int k = 0, hata = 0;
    while (fgets(satir, sizeof satir, fp) && k < m) {
        long long tic; int sek, n, nk, np; double P, t0, D, dp, snr, sde, sr;
        if (sscanf(satir, "%lld,%d,%d,%d,%d,%lf,%lf,%lf,%lf,%lf,%lf,%lf", &tic, &sek, &n, &nk, &np,
                   &P, &t0, &D, &dp, &snr, &sde, &sr) != 12) continue;
        const Aday *a = &c[k++];
        int ok = (tic == a->tic) &&
                 (fabs(P - a->periyot) / P < 1e-6 || fabs(sr - a->sr) / sr < 1e-6) &&
                 fabs(sde - a->sde) < 1e-3;
        if (!ok) {
            if (hata < 5) fprintf(stderr, "uyumsuz: TIC %lld ref P=%.6f SDE=%.3f, bu P=%.6f SDE=%.3f\n",
                                  tic, P, sde, a->periyot, a->sde);
            hata++;
        }
    }
    fclose(fp);
    if (k != m) { fprintf(stderr, "referansta %d satır, bu koşuda %d yıldız\n", k, m); return 0; }
    fprintf(stderr, "referansla karşılaştırma: %d/%d yıldız uyumlu\n", m - hata, m);
    return hata == 0;
}

/* ------------------------------------------------------------------ main */
static void kullanim(const char *p)
{
    fprintf(stderr,
        "Kullanım: %s -i paket.lcb -o adaylar.csv [seçenekler]\n"
        "  --pmin G        en kısa periyot, gün (0.5)\n"
        "  --pmax G        en uzun periyot, gün (13; en çok taban/2)\n"
        "  --kutu DK       faz kutusu genişliği, dakika (15)\n"
        "  --detrend G     kayan medyan penceresi, gün (0.75)\n"
        "  --onbin DK      önceden binleme genişliği, dakika (0 = kapalı)\n"
        "  --olc           bench.h ile ölç (1 ısınma + 5 tekrar), BENCH_CSV'ye kaydet\n"
        "  --ref DOSYA     sonucu referans CSV ile karşılaştır (dogru sütunu)\n", p);
    exit(1);
}

int main(int argc, char **argv)
{
    const char *giris = NULL, *cikis = NULL, *ref = NULL;
    int olc = 0;
    Ayar a = { .pmin = 0.5, .pmax = 13.0, .kutu_gun = 15.0 / 1440, .detrend_gun = 0.75,
               .onbin_gun = 0.0, .qmax = 0.15 };
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-i") && i + 1 < argc) giris = argv[++i];
        else if (!strcmp(argv[i], "-o") && i + 1 < argc) cikis = argv[++i];
        else if (!strcmp(argv[i], "--ref") && i + 1 < argc) ref = argv[++i];
        else if (!strcmp(argv[i], "--pmin") && i + 1 < argc) a.pmin = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pmax") && i + 1 < argc) a.pmax = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kutu") && i + 1 < argc) a.kutu_gun = atof(argv[++i]) / 1440;
        else if (!strcmp(argv[i], "--detrend") && i + 1 < argc) a.detrend_gun = atof(argv[++i]);
        else if (!strcmp(argv[i], "--onbin") && i + 1 < argc) a.onbin_gun = atof(argv[++i]) / 1440;
        else if (!strcmp(argv[i], "--olc")) olc = 1;
        else kullanim(argv[0]);
    }
    if (!giris || !cikis) kullanim(argv[0]);

    /* Süre ızgarası: 1, 1,5, 2, 3, 4,5, 6 saat (kutu sayısına yuvarlanır, artan sırada). */
    const double saat[] = { 1.0, 1.5, 2.0, 3.0, 4.5, 6.0 };
    a.nsure = 0;
    for (int d = 0; d < 6; d++) {
        int k = (int)lround(saat[d] / 24.0 / a.kutu_gun);
        if (k < 1) k = 1;
        if (a.nsure == 0 || k > a.kutu_sure[a.nsure - 1]) a.kutu_sure[a.nsure++] = k;
    }

    int m;
    Yildiz *y = paket_oku(giris, &m);
    long long npt = 0;
    for (int k = 0; k < m; k++) npt += y[k].n;
    fprintf(stderr, "%s: %d yıldız, %lld nokta, p = %d\n", giris, m, npt, omp_get_max_threads());

    Aday *c = calloc(m, sizeof *c);
    Is is = { y, m, &a, c };
    double sure;
    if (olc) {
        sure = bench_olc(hepsini_isle, &is);
    } else {
        double t0 = omp_get_wtime();
        hepsini_isle(&is);
        sure = omp_get_wtime() - t0;
    }
    csv_yaz(cikis, c, m);
    int dogru = ref ? ref_karsilastir(ref, c, m) : 1;
    fprintf(stderr, "süre: %.3f s  (%.2f yıldız/s)\n", sure, m / sure);

    if (olc) {
        const char *ad = strrchr(giris, '/');
        ad = ad ? ad + 1 : giris;
        bench_kaydet("kolektif_otegezegen", YONTEM_ADI, ad, sure, "yildiz/s", m / sure, dogru);
    }
    for (int k = 0; k < m; k++) { free(y[k].t); free(y[k].f); }
    free(y); free(c);
    return dogru ? 0 : 2;
}
