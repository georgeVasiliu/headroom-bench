#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define NN 178
static int n = NN;
/* padded array: pa[p] valid for p in [1..n], zeros outside */
static signed char Abuf[3 * NN + 4];
static signed char *pa = Abuf + NN;
static int C[NN + 2];
static long long E;

static unsigned long long s[4];
static inline unsigned long long rotl(unsigned long long x, int k) { return (x << k) | (x >> (64 - k)); }
static inline unsigned long long xoshiro(void) {
    unsigned long long result = rotl(s[1] * 5, 7) * 9;
    unsigned long long t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return result;
}
static inline int rndn(int m) { return (int)(xoshiro() % (unsigned long long)m); }
static inline double urand(void) { return (double)(xoshiro() >> 11) * (1.0 / 9007199254740992.0); }

static void full_compute(void) {
    E = 0;
    for (int k = 1; k < n; k++) { int c = 0; for (int i = 1; i + k <= n; i++) c += pa[i] * pa[i + k]; C[k] = c; E += (long long)c * c; }
}

/* delta of flipping p (single spin); also fills dtmp */
static int dtmp[NN + 2];
static inline long long deltaE(int p) {
    const signed char *pp = pa + p;
    int ap = pp[0];
    long long de = 0;
    for (int k = 1; k < n; k++) {
        int d = (pp[-k] + pp[k]) * ap;
        dtmp[k] = d;
        de += (long long)d * (d - C[k]);
    }
    return 4 * de;
}
static inline void apply(int p) {
    int ap = pa[p];
    const signed char *pp = pa + p;
    for (int k = 1; k < n; k++) C[k] -= 2 * ((pp[-k] + pp[k]) * ap);
    pa[p] = -ap;
}

static void write_seq(const char *path) {
    char buf[NN + 3];
    for (int i = 1; i <= n; i++) buf[i - 1] = (pa[i] > 0 ? '+' : '-');
    buf[n] = '\n'; buf[n + 1] = 0;
    FILE *f = fopen(path, "w");
    if (f) { fputs(buf, f); fclose(f); }
}

static long long bestE;
static signed char besta[NN + 2];
static const char *outpath;
static int verbose;

static void record(const char *tag) {
    if (E < bestE) {
        bestE = E;
        for (int i = 1; i <= n; i++) besta[i] = pa[i];
        write_seq(outpath);
        if (verbose) { printf("%s E=%lld F=%.3f score=%lld\n", tag, bestE, (double)n * n / (2.0 * bestE), 15842000000LL / bestE); fflush(stdout); }
    }
}

int main(int argc, char **argv) {
    int mode = argc > 1 ? atoi(argv[1]) : 1;        /* 0 free, 1 skew */
    double tlim = argc > 2 ? atof(argv[2]) : 10.0;
    outpath = argc > 3 ? argv[3] : "/work/best.txt";
    unsigned long long seed = argc > 4 ? strtoull(argv[4], 0, 10) : 12345;
    double T0 = argc > 5 ? atof(argv[5]) : 300.0;
    double Tend = argc > 6 ? atof(argv[6]) : 1.0;
    long long cycle = argc > 7 ? atoll(argv[7]) : 2000;   /* sweeps per cooling cycle */
    verbose = argc > 8 ? atoi(argv[8]) : 0;
    s[0] = seed * 0x9E3779B97F4A7C15ULL + 1; s[1] = seed ^ 0x1234567ULL; s[2] = seed * 6364136223846793005ULL + 1442695040888963407ULL; s[3] = seed + 0x9E3779B9ULL;
    for (int i = 0; i < 20; i++) xoshiro();
    for (int i = -NN; i <= 2 * NN; i++) pa[i] = 0;
    bestE = 1LL << 60;

    int skew = (mode == 1);
    int lim = skew ? n / 2 : n;
    clock_t t0 = clock();
    long long flips = 0;
    int cyclecount = 0;
    while (1) {
        /* init random */
        for (int i = 1; i <= n; i++) pa[i] = 0;
        if (skew) {
            for (int i = 1; i <= n / 2; i++) { signed char v = (rndn(2) ? 1 : -1); pa[i] = v; pa[n + 1 - i] = (i & 1) ? -v : v; }
        } else {
            for (int i = 1; i <= n; i++) pa[i] = (rndn(2) ? 1 : -1);
        }
        full_compute();
        record("init");
        /* SA */
        double ratio = pow(Tend / T0, 1.0 / (double)cycle);
        double T = T0;
        for (long long sw = 0; sw < cycle; sw++) {
            float invT = (float)(1.0 / T);
            for (int j = 0; j < lim; j++) {
                int p = 1 + rndn(lim);
                if (skew) {
                    int m = n + 1 - p;
                    long long d1 = deltaE(p); apply(p); E += d1;
                    long long d2 = 0;
                    if (m != p) { d2 = deltaE(m); apply(m); E += d2; }
                    long long de = d1 + d2;
                    if (de > 0 && urand() >= (double)expf(-(float)de * invT)) {
                        long long r; if (m != p) { r = deltaE(m); apply(m); E += r; } r = deltaE(p); apply(p); E += r;
                    }
                } else {
                    long long de = deltaE(p);
                    if (de <= 0 || urand() < (double)expf(-(float)de * invT)) { apply(p); E += de; }
                }
            }
            flips += lim;
            T *= ratio;
            if (E < bestE) record("sa");
        }
        cyclecount++;
        if (verbose && (cyclecount % 10 == 0)) { printf("cycle %d bestE=%lld\n", cyclecount, bestE); fflush(stdout); }
        if ((double)(clock() - t0) / CLOCKS_PER_SEC > tlim) break;
    }
    printf("FINAL bestE=%lld F=%.4f score=%lld cycles=%d flips=%lld\n", bestE, (double)n * n / (2.0 * bestE), 15842000000LL / bestE, cyclecount, flips);
    return 0;
}
