#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define NN 178
static int n = NN;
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

static void full_compute(void) {
    E = 0;
    for (int k = 1; k < n; k++) { int c = 0; for (int i = 1; i + k <= n; i++) c += pa[i] * pa[i + k]; C[k] = c; E += (long long)c * c; }
}
static inline long long deltaE(int p) {
    const signed char *pp = pa + p;
    int ap = pp[0];
    long long de = 0;
    for (int k = 1; k < n; k++) { int d = (pp[-k] + pp[k]) * ap; de += (long long)d * (d - C[k]); }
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
static void record(void) {
    if (E < bestE) {
        bestE = E;
        for (int i = 1; i <= n; i++) besta[i] = pa[i];
        write_seq(outpath);
        printf("E=%lld F=%.4f score=%lld\n", bestE, (double)n * n / (2.0 * bestE), 15842000000LL / bestE); fflush(stdout);
    }
}

int main(int argc, char **argv) {
    double tlim = argc > 1 ? atof(argv[1]) : 10.0;
    outpath = argc > 2 ? argv[2] : "/work/best.txt";
    unsigned long long seed = argc > 3 ? strtoull(argv[3], 0, 10) : 12345;
    int ten1 = argc > 4 ? atoi(argv[4]) : 10;
    int ten2 = argc > 5 ? atoi(argv[5]) : 20;
    long long stagn = argc > 6 ? atoll(argv[6]) : 20000;
    int verbose = argc > 7 ? atoi(argv[7]) : 0;
    s[0] = seed * 0x9E3779B97F4A7C15ULL + 1; s[1] = seed ^ 0x1234567ULL; s[2] = seed * 6364136223846793005ULL + 1442695040888963407ULL; s[3] = seed + 0x9E3779B9ULL;
    for (int i = 0; i < 20; i++) xoshiro();
    for (int i = -NN; i <= 2 * NN; i++) pa[i] = 0;
    bestE = 1LL << 60;
    clock_t t0 = clock();
    int tabu[NN + 2];
    long long runs = 0, steps = 0;
    while (1) {
        for (int i = 1; i <= n; i++) pa[i] = (rndn(2) ? 1 : -1);
        full_compute();
        record();
        for (int p = 0; p <= n + 1; p++) tabu[p] = 0;
        long long it = 1, bestRun = E, lastImp = 0;
        while (it - lastImp < stagn) {
            int bp = -1; long long bv = 1LL << 60;
            for (int p = 1; p <= n; p++) {
                long long de = deltaE(p);
                long long v = E + de;
                if (tabu[p] > it && v >= bestE) continue;
                if (v < bv) { bv = v; bp = p; }
            }
            if (bp < 0) { for (int p = 1; p <= n; p++) tabu[p] = 0; continue; }
            apply(bp); E = bv;
            tabu[bp] = (int)(it + ten1 + rndn(ten2 - ten1 + 1));
            it++; steps++;
            if (E < bestRun) { bestRun = E; lastImp = it; if (E < bestE) record(); }
        }
        runs++;
        if (verbose) { printf("run %lld bestRun=%lld bestE=%lld\n", runs, bestRun, bestE); fflush(stdout); }
        if ((double)(clock() - t0) / CLOCKS_PER_SEC > tlim) break;
    }
    printf("FINAL bestE=%lld F=%.4f score=%lld runs=%lld steps=%lld\n", bestE, (double)n * n / (2.0 * bestE), 15842000000LL / bestE, runs, steps);
    return 0;
}
