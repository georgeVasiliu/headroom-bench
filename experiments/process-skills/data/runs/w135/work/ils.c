/* Iterated local search (descent + perturbation) for LABS */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 512
static int n = 178;
static signed char a[MAXN], bestA[MAXN], saveA[MAXN];
static int C[MAXN], saveC[MAXN], dE[MAXN];
static int E, bestE, saveE;
static unsigned long long rs = 88172645463325252ULL;
static const char *outfile = "/work/best_ils.txt";
static double t0;
static double cputime(void) { return (double)clock() / CLOCKS_PER_SEC; }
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
    a[j] = (signed char)-aj;
}
static void savebest(void) {
    FILE *f = fopen(outfile, "w");
    if (!f) return;
    for (int i = 0; i < n; i++) fputc(bestA[i] > 0 ? '+' : '-', f);
    fputc('\n', f); fclose(f);
}

int main(int argc, char **argv) {
    unsigned seed = argc > 1 ? (unsigned)atoi(argv[1]) : 1u;
    double tlimit = argc > 2 ? atof(argv[2]) : 30.0;
    if (argc > 3) outfile = argv[3];
    const char *start = argc > 4 ? argv[4] : NULL;
    rs = 88172645463325252ULL ^ ((unsigned long long)seed * 0x9E3779B97F4A7C15ULL + 12345);
    for (int i = 0; i < 20; i++) rnd();
    t0 = cputime();
    if (start) {
        FILE *f = fopen(start, "r");
        if (f) { int idx = 0, ch; while ((ch = fgetc(f)) != EOF && idx < n) { if (ch == '+') a[idx++] = 1; else if (ch == '-') a[idx++] = -1; } fclose(f); }
    }
    recompute();
    bestE = E; memcpy(bestA, a, n); savebest();
    fprintf(stderr, "start E=%d\n", E);
    computeDE();
    /* initial descent */
    long long iters = 0, ok = 0;
    int kmax = 4;
    int fails = 0;
    while (cputime() - t0 < tlimit) {
        iters++;
        memcpy(saveA, a, n); memcpy(saveC, C, sizeof(int)*n); saveE = E;
        int k = 1 + rndi(kmax);
        for (int t = 0; t < k; t++) { int j = rndi(n); applyflip(j); }
        computeDE();
        E = 0; for (int kk = 1; kk < n; kk++) E += C[kk] * C[kk];
        /* descend */
        int moved = 1;
        while (moved) {
            moved = 0;
            int bd = 0, bj = -1;
            for (int j = 0; j < n; j++) if (dE[j] < bd) { bd = dE[j]; bj = j; }
            if (bj >= 0) { applyflip(bj); E += bd; computeDE(); moved = 1; }
        }
        if (E < bestE) { bestE = E; memcpy(bestA, a, n); savebest();
            fprintf(stderr, "[%6.2fs] E=%d F=%.3f score=%lld\n", cputime() - t0, bestE, (double)n * n / (2.0 * bestE), 15842000000LL / bestE); }
        if (E <= saveE) { ok++; fails = 0; if (kmax < 12) kmax++; }
        else {
            fails++;
            if (rndi(50) == 0) { if (kmax < 16) kmax++; }
            else { memcpy(a, saveA, n); memcpy(C, saveC, sizeof(int)*n); E = saveE; computeDE(); }
            if (fails > 200) { kmax = 3; fails = 0; }
        }
    }
    fprintf(stderr, "done iters=%lld ok=%lld bestE=%d score=%lld\n", iters, ok, bestE, 15842000000LL / bestE);
    memcpy(a, bestA, n); recompute(); fprintf(stderr, "verify E=%d\n", E);
    savebest();
    return 0;
}
