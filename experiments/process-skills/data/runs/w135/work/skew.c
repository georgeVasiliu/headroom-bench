/* Skew-symmetric tabu search for LABS.
   Constraint: a[n-1-i] = (-1)^(i+1) * a[i]  (0-indexed i, i.e. 1-indexed a_{n+1-i}=(-1)^{i+1}a_i)
   Moves: flip the pair (p, n-1-p). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 512
static int n = 178, h;
static signed char a[MAXN], bestA[MAXN];
static int C[MAXN], dE[MAXN], tabu[MAXN];
static int E, bestE;
static unsigned long long rs = 88172645463325252ULL;
static const char *outfile = "/work/best_sk.txt";
static double t0;
static long long steps = 0;
static double cputime(void) { return (double)clock() / CLOCKS_PER_SEC; }
static inline unsigned long long rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline int rndi(int m) { return (int)(rnd() % (unsigned)m); }

static void recompute(void) {
    E = 0;
    for (int k = 1; k < n; k++) { int s = 0; for (int i = 0; i + k < n; i++) s += a[i] * a[i + k]; C[k] = s; E += s * s; }
}

/* delta_k for flipping positions p and q */
static inline int dk(int k, int p, int q) {
    int d = 0;
    if (k <= p) d -= 2 * a[p] * a[p - k];
    if (p + k < n) d -= 2 * a[p] * a[p + k];
    if (k <= q) d -= 2 * a[q] * a[q - k];
    if (q + k < n) d -= 2 * a[q] * a[q + k];
    if (k == q - p) d += 4 * a[p] * a[q];
    return d;
}

static void computeDE(void) {
    for (int p = 0; p < h; p++) {
        int q = n - 1 - p, d = 0;
        for (int k = 1; k < n; k++) { int dl = dk(k, p, q); if (dl) d += 2 * C[k] * dl + dl * dl; }
        dE[p] = d;
    }
}

static void applypair(int p) {
    int q = n - 1 - p;
    for (int k = 1; k < n; k++) C[k] += dk(k, p, q);
    a[p] = (signed char)-a[p];
    a[q] = (signed char)-a[q];
}

static void savebest(void) {
    FILE *f = fopen(outfile, "w");
    if (!f) return;
    for (int i = 0; i < n; i++) fputc(bestA[i] > 0 ? '+' : '-', f);
    fputc('\n', f);
    fclose(f);
}

static void init_skew(void) {
    for (int i = 0; i < h; i++) a[i] = (signed char)((rnd() & 1) ? 1 : -1);
    for (int i = 0; i < h; i++) { int j = n - 1 - i; a[j] = (signed char)((((i + 1) & 1) ? 1 : -1) * a[i]); }
}

int main(int argc, char **argv) {
    unsigned seed = argc > 1 ? (unsigned)atoi(argv[1]) : 1u;
    int tlo = argc > 2 ? atoi(argv[2]) : 20;
    int thi = argc > 3 ? atoi(argv[3]) : 50;
    int stall = argc > 4 ? atoi(argv[4]) : 5000;
    double tlimit = argc > 5 ? atof(argv[5]) : 30.0;
    if (argc > 6) outfile = argv[6];
    h = n / 2;
    rs = 88172645463325252ULL ^ ((unsigned long long)seed * 0x9E3779B97F4A7C15ULL + 12345);
    for (int i = 0; i < 20; i++) rnd();
    t0 = cputime();
    bestE = 1 << 30;
    for (int i = 0; i < n; i++) bestA[i] = 1;
    long long restarts = 0;
    while (cputime() - t0 < tlimit) {
        restarts++;
        init_skew();
        recompute();
        computeDE();
        for (int i = 0; i < h; i++) tabu[i] = 0;
        int iter = 0, lastImp = 0;
        while (iter - lastImp < stall && cputime() - t0 < tlimit) {
            iter++;
            int bd = 1 << 30, bp = -1;
            for (int j = 0; j < h; j++) if (dE[j] < bd && (tabu[j] <= iter || E + dE[j] < bestE)) { bd = dE[j]; bp = j; }
            if (bp < 0) for (int j = 0; j < h; j++) if (dE[j] < bd) { bd = dE[j]; bp = j; }
            applypair(bp);
            E += bd;
            tabu[bp] = iter + tlo + rndi(thi - tlo + 1);
            computeDE();
            steps++;
            if (E < bestE) {
                bestE = E; lastImp = iter;
                memcpy(bestA, a, n); savebest();
                fprintf(stderr, "[%7.2fs] r=%lld it=%d new best E=%d F=%.3f score=%lld\n",
                        cputime() - t0, restarts, iter, bestE, (double)n * n / (2.0 * bestE), 15842000000LL / bestE);
            }
        }
    }
    fprintf(stderr, "done E=%d steps=%lld restarts=%lld\n", bestE, steps, restarts);
    savebest();
    return 0;
}
