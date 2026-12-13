#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 512

static int n = 178;
static signed char a[MAXN], bestA[MAXN];
static int C[MAXN];
static int dE[MAXN];
static int tabu[MAXN];
static int E, bestE;
static unsigned long long rs = 88172645463325252ULL;
static const char *outfile = "/work/best.txt";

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

int main(int argc, char **argv) {
    unsigned seed = argc > 1 ? (unsigned)atoi(argv[1]) : 1u;
    int tlo = argc > 2 ? atoi(argv[2]) : n / 2;
    int thi = argc > 3 ? atoi(argv[3]) : n;
    int stall = argc > 4 ? atoi(argv[4]) : 20000;
    double tlimit = argc > 5 ? atof(argv[5]) : 60.0;
    if (argc > 6) outfile = argv[6];
    rs = 88172645463325252ULL ^ ((unsigned long long)seed * 0x9E3779B97F4A7C15ULL + 12345);
    for (int i = 0; i < 10; i++) rnd();

    bestE = 1 << 30;
    for (int i = 0; i < n; i++) bestA[i] = 1;

    /* optional start file */
    if (argc > 7) {
        FILE *f = fopen(argv[7], "r");
        if (f) {
            char buf[4096]; int idx = 0; int ch;
            while ((ch = fgetc(f)) != EOF) {
                if (ch == '+') buf[idx++] = 1;
                else if (ch == '-') buf[idx++] = -1;
                if (idx >= n) break;
            }
            fclose(f);
            if (idx == n) {
                for (int i = 0; i < n; i++) { a[i] = buf[i]; bestA[i] = buf[i]; }
                recompute();
                bestE = E;
                fprintf(stderr, "start E=%d\n", E);
            }
        }
    }

    long long totalsteps = 0, restarts = 0;
    double t0 = cputime();
    while (1) {
        if (restarts > 0 && cputime() - t0 > tlimit) break;
        if (restarts == 0 && cputime() - t0 > tlimit) break;
        restarts++;
        for (int i = 0; i < n; i++) { a[i] = (signed char)((rnd() & 1) ? 1 : -1); tabu[i] = 0; }
        recompute();
        computeDE();
        int iter = 0, lastImp = 0;
        while (iter - lastImp < stall) {
            iter++;
            int bd = 1 << 30, bj = -1;
            for (int j = 0; j < n; j++) {
                if (dE[j] < bd && (tabu[j] <= iter || E + dE[j] < bestE)) { bd = dE[j]; bj = j; }
            }
            if (bj < 0) {
                for (int j = 0; j < n; j++) if (dE[j] < bd) { bd = dE[j]; bj = j; }
            }
            int j = bj;
            applyflip(j);
            E += bd;
            tabu[j] = iter + tlo + rndi(thi - tlo + 1);
            computeDE();
            totalsteps++;
            if (E < bestE) {
                bestE = E; lastImp = iter;
                for (int i = 0; i < n; i++) bestA[i] = a[i];
                savebest();
                if (getenv("QUIET")==NULL) fprintf(stderr, "[%8.2fs] restarts=%lld it=%d new best E=%d score=%lld\n",
                        cputime() - t0, restarts, iter, bestE, 15842000000LL / bestE);
            }
            if ((totalsteps & 0xFFFF) == 0 && cputime() - t0 > tlimit) break;
        }
    }
    fprintf(stderr, "done: E=%d steps=%lld restarts=%lld time=%.1f\n", bestE, totalsteps, restarts, cputime() - t0);
    savebest();
    return 0;
}
