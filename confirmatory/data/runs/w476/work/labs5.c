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
static inline double urand(void) { return (double)(xoshiro() >> 11) * (1.0 / 9007199254740992.0); }
static void full_compute(void) {
    E = 0;
    for (int k = 1; k < n; k++) { int c = 0; for (int i = 1; i + k <= n; i++) c += pa[i] * pa[i + k]; C[k] = c; E += (long long)c * c; }
}
static inline long long deltaE(int p) {
    const signed char *pp = pa + p; int ap = pp[0]; long long de = 0;
    for (int k = 1; k < n; k++) { int d = (pp[-k] + pp[k]) * ap; de += (long long)d * (d - C[k]); }
    return 4 * de;
}
static inline void apply(int p) {
    int ap = pa[p]; const signed char *pp = pa + p;
    for (int k = 1; k < n; k++) C[k] -= 2 * ((pp[-k] + pp[k]) * ap);
    pa[p] = -ap;
}
static const char *outpath;
static long long bestE;
static signed char besta[NN + 2];
static void write_seq(const char *path) {
    char buf[NN + 3];
    for (int i = 1; i <= n; i++) buf[i - 1] = (pa[i] > 0 ? '+' : '-');
    buf[n] = '\n'; buf[n + 1] = 0;
    FILE *f = fopen(path, "w"); if (f) { fputs(buf, f); fclose(f); }
}
static void record(const char *tag) {
    if (E < bestE) {
        bestE = E;
        for (int i = 1; i <= n; i++) besta[i] = pa[i];
        write_seq(outpath);
        printf("%s E=%lld F=%.4f score=%lld\n", tag, bestE, (double)n * n / (2.0 * bestE), 15842000000LL / bestE); fflush(stdout);
    }
}
static int isprime(int x) { if (x < 2) return 0; for (int d = 2; d * d <= x; d++) if (x % d == 0) return 0; return 1; }
static int legL[512];
static void legendre(int p) {
    char isq[512]; memset(isq, 0, sizeof(isq));
    for (int i = 1; i < p; i++) isq[(i * i) % p] = 1;
    for (int i = 0; i < p; i++) legL[i] = (i == 0) ? 1 : (isq[i] ? 1 : -1);
}
int main(int argc, char **argv) {
    double tlim = argc > 1 ? atof(argv[1]) : 20.0;
    outpath = argc > 2 ? argv[2] : "/work/best.txt";
    unsigned long long seed = argc > 3 ? strtoull(argv[3], 0, 10) : 12345;
    double T0 = argc > 4 ? atof(argv[4]) : 100.0;
    double Tend = argc > 5 ? atof(argv[5]) : 0.5;
    long long cyc = argc > 6 ? atoll(argv[6]) : 3000;
    int doA = argc > 7 ? atoi(argv[7]) : 1;
    s[0] = seed * 0x9E3779B97F4A7C15ULL + 1; s[1] = seed ^ 0x1234567ULL; s[2] = seed * 6364136223846793005ULL + 1442695040888963407ULL; s[3] = seed + 0x9E3779B9ULL;
    for (int i = 0; i < 20; i++) xoshiro();
    for (int i = -NN; i <= 2 * NN; i++) pa[i] = 0;
    bestE = 1LL << 60;
    clock_t t0 = clock();
    if (doA) {
        int primes[12] = {179, 181, 173, 167, 163, 157, 151, 149, 139, 131, 137, 127};
        for (int pi = 0; pi < 12; pi++) {
            int p = primes[pi]; if (!isprime(p)) continue;
            legendre(p);
            for (int c = 1; c < p; c++) for (int r = 0; r < p; r++) {
                long long EE = 0; int a[NN + 2];
                for (int i = 1; i <= n; i++) a[i] = legL[(int)(((long long)c * i + r) % p)];
                for (int k = 1; k < n; k++) { int cc = 0; for (int i = 1; i + k <= n; i++) cc += a[i] * a[i + k]; EE += (long long)cc * cc; }
                if (EE < bestE) {
                    bestE = EE;
                    for (int i = 1; i <= n; i++) pa[i] = besta[i] = a[i];
                    write_seq(outpath);
                    printf("seed p=%d c=%d r=%d E=%lld F=%.4f score=%lld\n", p, c, r, EE, (double)n * n / (2.0 * EE), 15842000000LL / EE); fflush(stdout);
                }
            }
        }
    }
    /* SA refinement from perturbed best */
    double ratio = pow(Tend / T0, 1.0 / (double)cyc);
    long long cycles = 0;
    while (1) {
        int q;
        int mode = rndn(100);
        if (mode < 45) q = 1 + rndn(6);
        else if (mode < 85) q = 1 + rndn(40);
        else q = 1 + rndn(n);
        for (int i = 1; i <= n; i++) pa[i] = besta[i];
        for (int j = 0; j < q; j++) { int p = 1 + rndn(n); pa[p] = -pa[p]; }
        full_compute();
        record("start");
        double T = T0;
        for (long long sw = 0; sw < cyc; sw++) {
            float invT = (float)(1.0 / T);
            for (int j = 0; j < n; j++) {
                int p = 1 + rndn(n);
                long long de = deltaE(p);
                if (de <= 0 || urand() < (double)expf(-(float)de * invT)) { apply(p); E += de; }
            }
            T *= ratio;
            if (E < bestE) record("sa");
        }
        cycles++;
        if ((double)(clock() - t0) / CLOCKS_PER_SEC > tlim) break;
    }
    printf("FINAL bestE=%lld F=%.4f score=%lld cycles=%lld\n", bestE, (double)n * n / (2.0 * bestE), 15842000000LL / bestE, cycles);
    return 0;
}
