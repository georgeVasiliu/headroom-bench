#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define NN 178
static int n = NN;
static signed char a[NN + 2];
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
    for (int k = 1; k < n; k++) { int c = 0; for (int i = 1; i + k <= n; i++) c += a[i] * a[i + k]; C[k] = c; E += (long long)c * c; }
}

static long long deltaE(int p, int *d_out) {
    long long de = 0; signed char ap = a[p];
    int lo = p - 1, hi = n - p;
    for (int k = 1; k < n; k++) {
        int d = 0;
        if (k <= lo) d += a[p - k];
        if (k <= hi) d += a[p + k];
        d *= ap;
        d_out[k] = d;
        if (d) de += -4LL * C[k] * d + 4LL * d * d;
    }
    return de;
}
static inline void apply(int p, int *d) {
    for (int k = 1; k < n; k++) C[k] -= 2 * d[k];
    a[p] = -a[p];
}

static int order[NN];
static int dtmp[NN + 2];

/* returns de applied */
static long long flip_pair(int p) {
    /* for skew mode: flip p and mirror */
    int m = n + 1 - p;
    long long de = deltaE(p, dtmp);
    apply(p, dtmp); E += de;
    if (m != p) {
        long long de2 = deltaE(m, dtmp);
        apply(m, dtmp); E += de2;
        de += de2;
    }
    return de;
}

static void descend(int skew) {
    int improved = 1;
    while (improved) {
        improved = 0;
        int lim = skew ? (n / 2) : n;
        for (int i = 0; i < lim; i++) order[i] = i + 1;
        for (int i = lim - 1; i > 0; i--) { int j = rndn(i + 1); int t = order[i]; order[i] = order[j]; order[j] = t; }
        for (int idx = 0; idx < lim; idx++) {
            int p = order[idx];
            if (skew) {
                /* evaluate pair flip cost */
                long long de = 0;
                int m = n + 1 - p;
                long long d1 = deltaE(p, dtmp);
                apply(p, dtmp); E += d1;
                long long d2 = 0;
                if (m != p) { d2 = deltaE(m, dtmp); apply(m, dtmp); E += d2; }
                de = d1 + d2;
                if (de >= 0) {
                    /* revert */
                    long long r;
                    r = deltaE(m, dtmp); apply(m, dtmp); E += r;
                    r = deltaE(p, dtmp); apply(p, dtmp); E += r;
                } else improved = 1;
            } else {
                long long de = deltaE(p, dtmp);
                if (de < 0) { apply(p, dtmp); E += de; improved = 1; }
            }
        }
    }
}

static void set_skew(void) {
    for (int i = 1; i <= n / 2; i++) {
        signed char v = (rndn(2) ? 1 : -1);
        a[i] = v;
        int m = n + 1 - i;
        /* a_{n+1-i} = (-1)^{i+1} a_i */
        a[m] = (i % 2 == 1) ? v : -v;
    }
}

static void write_seq(const char *path) {
    char buf[NN + 3];
    for (int i = 1; i <= n; i++) buf[i - 1] = (a[i] > 0 ? '+' : '-');
    buf[n] = '\n'; buf[n + 1] = 0;
    FILE *f = fopen(path, "w");
    if (f) { fputs(buf, f); fclose(f); }
}

int main(int argc, char **argv) {
    int mode = argc > 1 ? atoi(argv[1]) : 0;      /* 0 free, 1 skew, 2 SA free, 3 SA skew */
    double tlim = argc > 2 ? atof(argv[2]) : 10.0;
    const char *out = argc > 3 ? argv[3] : "/work/best.txt";
    unsigned long long seed = argc > 4 ? strtoull(argv[4], 0, 10) : 12345;
    s[0] = seed * 0x9E3779B97F4A7C15ULL + 1; s[1] = seed ^ 0x1234567ULL; s[2] = seed * 6364136223846793005ULL + 1442695040888963407ULL; s[3] = seed + 0x9E3779B9ULL;
    for (int i = 0; i < 20; i++) xoshiro();

    long long bestE = 1LL << 60;
    signed char besta[NN + 2];
    clock_t t0 = clock();
    double elapsed = 0;
    int iter = 0;

    while (1) {
        /* init */
        if (mode == 1 || mode == 3) set_skew(); else { for (int i = 1; i <= n; i++) a[i] = (rndn(2) ? 1 : -1); }
        full_compute();
        int skew = (mode == 1 || mode == 3);

        if (mode <= 1) {
            /* iterated local search */
            descend(skew);
            if (E < bestE) { bestE = E; memcpy(besta, a, sizeof(a)); write_seq(out);
                printf("E=%lld score=%lld\n", bestE, 15842000000LL / bestE); fflush(stdout); }
            for (int r = 0; r < 100000; r++) {
                long long curE = E;
                signed char sa[NN + 2]; memcpy(sa, a, sizeof(a)); int sC[NN + 2]; memcpy(sC, C, sizeof(C));
                int q = 2 + rndn(6);
                int lim = skew ? (n / 2) : n;
                for (int j = 0; j < q; j++) {
                    int p = 1 + rndn(lim);
                    if (skew) flip_pair(p); else { long long de = deltaE(p, dtmp); apply(p, dtmp); E += de; }
                }
                descend(skew);
                if (E <= curE) {
                    if (E < bestE) { bestE = E; memcpy(besta, a, sizeof(a)); write_seq(out);
                        printf("E=%lld score=%lld\n", bestE, 15842000000LL / bestE); fflush(stdout); }
                } else {
                    memcpy(a, sa, sizeof(a)); memcpy(C, sC, sizeof(C)); E = curE;
                }
                if ((r & 63) == 0) {
                    elapsed = (double)(clock() - t0) / CLOCKS_PER_SEC;
                    if (elapsed > tlim) break;
                }
            }
        } else {
            /* simulated annealing with geometric cooling */
            int lim = skew ? (n / 2) : n;
            double T = 8.0, Tend = 0.02;
            long long iters = 20000LL * n;
            for (long long it = 0; it < iters; it++) {
                T = 8.0 * pow(Tend / 8.0, (double)it / (double)iters);
                int p = 1 + rndn(lim);
                long long de;
                if (skew) {
                    int m = n + 1 - p;
                    long long d1 = deltaE(p, dtmp);
                    apply(p, dtmp); E += d1;
                    long long d2 = 0;
                    if (m != p) { d2 = deltaE(m, dtmp); apply(m, dtmp); E += d2; }
                    de = d1 + d2;
                    if (de > 0 && urand() >= exp(-(double)de / T)) {
                        long long r; r = deltaE(m, dtmp); apply(m, dtmp); E += r;
                        r = deltaE(p, dtmp); apply(p, dtmp); E += r;
                    }
                } else {
                    de = deltaE(p, dtmp);
                    if (de <= 0 || urand() < exp(-(double)de / T)) { apply(p, dtmp); E += de; }
                }
                if (E < bestE) { bestE = E; memcpy(besta, a, sizeof(a)); write_seq(out);
                    printf("E=%lld score=%lld\n", bestE, 15842000000LL / bestE); fflush(stdout); }
            }
        }
        iter++;
        elapsed = (double)(clock() - t0) / CLOCKS_PER_SEC;
        if (elapsed > tlim) break;
    }
    printf("FINAL bestE=%lld score=%lld\n", bestE, 15842000000LL / bestE);
    return 0;
}
