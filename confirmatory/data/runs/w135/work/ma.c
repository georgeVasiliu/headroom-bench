#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 512
#define POP 16

static int n = 178;
static signed char a[MAXN], bestA[MAXN];
static int C[MAXN], dE[MAXN], tabu[MAXN];
static int E, bestE;
static unsigned long long rs = 88172645463325252ULL;
static const char *outfile = "/work/best.txt";
static long long steps = 0;

static inline unsigned long long rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline int rndi(int m) { return (int)(rnd() % (unsigned)m); }

static void recompute(void) {
    E = 0;
    for (int k = 1; k < n; k++) { int s = 0; for (int i = 0; i + k < n; i++) s += a[i] * a[i + k]; C[k] = s; E += s * s; }
}

static void computeDE(void) {
    for (int j = 0; j < n; j++) {
        int d = 0, aj = a[j];
        int mL = j, mR = n - 1 - j;
        int m = mL < mR ? mL : mR;
        for (int k = 1; k <= m; k++) { int s = a[j - k] + a[j + k]; if (s) d += -4 * aj * C[k] * s + 16; }
        for (int k = m + 1; k <= mL; k++) d += -4 * aj * C[k] * a[j - k] + 4;
        for (int k = m + 1; k <= mR; k++) d += -4 * aj * C[k] * a[j + k] + 4;
        dE[j] = d;
    }
}

static void applyflip(int j) {
    int aj = a[j];
    for (int k = 1; k < n; k++) {
        int dl = 0;
        if (k <= j) dl -= 2 * aj * a[j - k];
        if (j + k < n) dl -= 2 * aj * a[j + k];
        C[k] += dl;
    }
    a[j] = -aj;
}

static void savebest(void) {
    FILE *f = fopen(outfile, "w");
    if (!f) return;
    for (int i = 0; i < n; i++) fputc(bestA[i] > 0 ? '+' : '-', f);
    fputc('\n', f);
    fclose(f);
}

static double cputime(void) { return (double)clock() / CLOCKS_PER_SEC; }
static double t0;

/* tabu search from a[] (assumed loaded), improve up to maxIter steps,
   restart-rule: stop when no global-best improvement for stall iterations.
   Writes the best sequence found (during the run) back into a[]. */
static int improve(int stall, int maxIter, int tlo, int thi) {
    recompute();
    computeDE();
    for (int i = 0; i < n; i++) tabu[i] = 0;
    int lbest = E;
    signed char lbestA[MAXN];
    memcpy(lbestA, a, n);
    if (E < bestE) { bestE = E; memcpy(bestA, a, n); savebest(); }
    int iter = 0, lastImp = 0;
    while (iter - lastImp < stall && iter < maxIter) {
        iter++;
        int bd = 1 << 30, bj = -1;
        for (int j = 0; j < n; j++) {
            if (dE[j] < bd && (tabu[j] <= iter || E + dE[j] < lbest)) { bd = dE[j]; bj = j; }
        }
        if (bj < 0) for (int j = 0; j < n; j++) if (dE[j] < bd) { bd = dE[j]; bj = j; }
        applyflip(bj);
        E += bd;
        tabu[bj] = iter + tlo + rndi(thi - tlo + 1);
        computeDE();
        steps++;
        if (E < lbest) {
            lbest = E; lastImp = iter;
            memcpy(lbestA, a, n);
            if (E < bestE) {
                bestE = E; memcpy(bestA, a, n); savebest();
                fprintf(stderr, "[%7.2fs] steps=%lld new best E=%d F=%.3f score=%lld\n",
                        cputime() - t0, steps, bestE, (double)n * n / (2.0 * bestE), 15842000000LL / bestE);
            }
        }
    }
    memcpy(a, lbestA, n);
    recompute();
    return lbest;
}

static int popE[POP];
static signed char popA[POP][MAXN];

static void putpop(int idx) {
    memcpy(popA[idx], a, n);
    recompute();
    popE[idx] = E;
}

int main(int argc, char **argv) {
    unsigned seed = argc > 1 ? (unsigned)atoi(argv[1]) : 1u;
    double tlimit = argc > 2 ? atof(argv[2]) : 60.0;
    int stallC = argc > 3 ? atoi(argv[3]) : 1500;
    int tlo = argc > 4 ? atoi(argv[4]) : 20;
    int thi = argc > 5 ? atoi(argv[5]) : 60;
    if (argc > 6) outfile = argv[6];
    rs = 88172645463325252ULL ^ ((unsigned long long)seed * 0x9E3779B97F4A7C15ULL + 12345);
    for (int i = 0; i < 20; i++) rnd();
    t0 = cputime();
    bestE = 1 << 30;
    for (int i = 0; i < n; i++) bestA[i] = 1;

    if (argc > 7) { /* start from file: seed population with it */
        FILE *f = fopen(argv[7], "r");
        if (f) {
            signed char buf[MAXN]; int idx = 0, ch;
            while ((ch = fgetc(f)) != EOF && idx < n) { if (ch == '+') buf[idx++] = 1; else if (ch == '-') buf[idx++] = -1; }
            fclose(f);
            if (idx == n) {
                memcpy(a, buf, n); recompute();
                bestE = E; memcpy(bestA, a, n); savebest();
                fprintf(stderr, "start E=%d\n", E);
            }
        }
    }

    /* init population */
    for (int p = 0; p < POP; p++) {
        if (bestE < (1 << 30)) { memcpy(a, bestA, n); if (p) { int k = 1 + rndi(14); for (int t = 0; t < k; t++) { int j = rndi(n); a[j] = (signed char)-a[j]; } } }
        else for (int i = 0; i < n; i++) a[i] = (signed char)((rnd() & 1) ? 1 : -1);
        improve(stallC, 40 * stallC, tlo, thi);
        putpop(p);
    }
    fprintf(stderr, "pop init done, best E=%d time=%.1f\n", bestE, cputime() - t0);

    long long gens = 0;
    int noimp = 0;
    int lastBestE = bestE;
    while (cputime() - t0 < tlimit) {
        gens++;
        /* tournament selection */
        int p1 = rndi(POP), p2 = rndi(POP), q1 = rndi(POP), q2 = rndi(POP);
        int i1 = popE[p1] <= popE[p2] ? p1 : p2;
        int i2 = popE[q1] <= popE[q2] ? q1 : q2;
        if (i1 == i2) i2 = (i1 + 1 + rndi(POP - 1)) % POP;
        /* uniform crossover */
        for (int i = 0; i < n; i++) a[i] = (rnd() & 1) ? popA[i1][i] : popA[i2][i];
        /* mutation */
        int nm = rndi(4); /* 0..3 */
        for (int t = 0; t < nm; t++) { int j = rndi(n); a[j] = (signed char)-a[j]; }
        improve(stallC, 30 * stallC, tlo, thi);
        recompute();
        /* replace worst if better */
        int w = 0;
        for (int p = 1; p < POP; p++) if (popE[p] > popE[w]) w = p;
        if (E < popE[w]) putpop(w);
        else if (rndi(8) == 0) putpop(rndi(POP)); /* keep some diversity */
        if (bestE < lastBestE) { lastBestE = bestE; noimp = 0; } else noimp++;
        if (noimp > 400) { /* diversify: re-randomize two worst */
            for (int t = 0; t < 2; t++) {
                int w2 = 0;
                for (int p = 1; p < POP; p++) if (popE[p] > popE[w2]) w2 = p;
                for (int i = 0; i < n; i++) a[i] = (signed char)((rnd() & 1) ? 1 : -1);
                improve(stallC, 30 * stallC, tlo, thi);
                putpop(w2);
            }
            noimp = 0;
        }
    }
    fprintf(stderr, "done gens=%lld steps=%lld bestE=%d score=%lld time=%.1f\n",
            gens, steps, bestE, 15842000000LL / bestE, cputime() - t0);
    memcpy(a, bestA, n); recompute();
    fprintf(stderr, "verify E=%d\n", E);
    savebest();
    return 0;
}
