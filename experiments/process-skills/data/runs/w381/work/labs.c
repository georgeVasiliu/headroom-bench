#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NM 256
static int n = 178;
static int a[NM + 2], C[NM + 2], R[NM + 2], cnt[NM + 2], tabuT[NM + 2];
static int E;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }

static double cpuNow(void) {
    struct timespec t;
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static void computeAll(void) {
    for (int k = 1; k < n; k++) {
        int c = 0;
        for (int i = 1; i + k <= n; i++) c += a[i] * a[i + k];
        C[k] = c;
    }
    E = 0;
    for (int k = 1; k < n; k++) E += C[k] * C[k];
}

static void printSeq(FILE *f) {
    for (int i = 1; i <= n; i++) fputc(a[i] > 0 ? '+' : '-', f);
    fputc('\n', f);
}

static int bestE, bestA[NM + 2];
static const char *outPath = "/work/best.txt";

static void saveBest(void) {
    FILE *f = fopen("/work/best_tmp.txt", "w");
    if (!f) return;
    int tmp[NM + 2];
    memcpy(tmp, a, sizeof(int) * (n + 2));
    memcpy(a, bestA, sizeof(int) * (n + 2));
    printSeq(f);
    memcpy(a, tmp, sizeof(int) * (n + 2));
    fclose(f);
    rename("/work/best_tmp.txt", outPath);
    printf("NEWBEST E=%d score=%lld\n", bestE, (long long)15842000000LL / bestE);
    fflush(stdout);
}

static void loadBest(void) {
    FILE *f = fopen(outPath, "r");
    if (!f) return;
    char buf[4096];
    int len = 0;
    int ch;
    while ((ch = fgetc(f)) != EOF) {
        if (ch == '+' || ch == '-') buf[len++] = (char)ch;
        if (len >= n) break;
    }
    fclose(f);
    if (len == n) {
        for (int i = 1; i <= n; i++) a[i] = buf[i - 1] == '+' ? 1 : -1;
        computeAll();
        if (E < bestE || bestE == 0) { bestE = E; memcpy(bestA, a, sizeof(int) * (n + 2)); }
    }
}

int main(int argc, char **argv) {
    double tlimit = argc > 1 ? atof(argv[1]) : 10.0;
    int tenureBase = argc > 2 ? atoi(argv[2]) : 10;
    int perturb = argc > 3 ? atoi(argv[3]) : 3;   /* bits flipped on restart from best; 0=random restart */
    unsigned long long seed = argc > 4 ? (unsigned long long)atoll(argv[4]) : 12345ULL;
    rs = seed * 2654435761ULL + 88172645463325252ULL;
    if (!rs) rs = 1;

    bestE = 0;
    loadBest();

    double t0 = cpuNow();
    long long iter = 0, totalIter = 0;
    int restarts = 0;

    /* initial random start */
    for (int i = 1; i <= n; i++) a[i] = (rnd() & 1) ? 1 : -1;
    computeAll();
    if (bestE == 0 || E < bestE) { bestE = E; memcpy(bestA, a, sizeof(int) * (n + 2)); saveBest(); }

    long long stallLimit;
    int lastImpIter;
    memset(tabuT, 0, sizeof(tabuT));
    lastImpIter = 0;

    while (cpuNow() - t0 < tlimit) {
        /* ---- evaluate full neighborhood ---- */
        for (int i = 1; i <= n; i++) { R[i] = 0; cnt[i] = 0; }
        for (int i = 1; i < n; i++) {
            int ai = a[i];
            for (int j = i + 1; j <= n; j++) {
                int c = C[j - i];
                R[i] += a[j] * c;
                R[j] += ai * c;
            }
        }
        for (int i = 1; i <= n; i++) {
            int lo = i - 1 < n - i ? i - 1 : n - i;
            int c = 0;
            for (int d = 1; d <= lo; d++) c += (a[i + d] == a[i - d]);
            cnt[i] = c;
        }
        int bi = -1;
        long long bd = 1LL << 60;
        for (int i = 1; i <= n; i++) {
            int u = 2 * i - n - 1; if (u < 0) u = -u;
            long long d = -4LL * a[i] * R[i] + 4LL * u + 16LL * (long long)cnt[i];
            if (tabuT[i] > iter && E + d >= bestE) continue;
            if (d < bd) { bd = d; bi = i; }
        }
        if (bi < 0) { /* all tabu: pick least-bad anyway */
            for (int i = 1; i <= n; i++) {
                int u = 2 * i - n - 1; if (u < 0) u = -u;
                long long d = -4LL * a[i] * R[i] + 4LL * u + 16LL * (long long)cnt[i];
                if (d < bd) { bd = d; bi = i; }
            }
        }
        /* ---- apply flip ---- */
        int p = bi;
        int ap = a[p];
        a[p] = -ap;
        E += (int)bd;
        for (int k = 1; k < n; k++) {
            int s = 0;
            if (p + k <= n) s += a[p + k];
            if (p - k >= 1) s += a[p - k];
            C[k] -= 2 * ap * s;
        }
        tabuT[p] = (int)(iter + tenureBase + (int)(rnd() % (unsigned)(n / 4 + 1)));
        iter++; totalIter++;
        if (E < bestE) {
            bestE = E;
            memcpy(bestA, a, sizeof(int) * (n + 2));
            saveBest();
            lastImpIter = (int)iter;
        }
        /* ---- restart condition ---- */
        stallLimit = 40LL * n + 200;
        if (iter - lastImpIter > stallLimit) {
            restarts++;
            if (perturb > 0 && bestE > 0) {
                memcpy(a, bestA, sizeof(int) * (n + 2));
                for (int t = 0; t < perturb; t++) { int q = 1 + (int)(rnd() % (unsigned)n); a[q] = -a[q]; }
            } else {
                for (int i = 1; i <= n; i++) a[i] = (rnd() & 1) ? 1 : -1;
            }
            computeAll();
            memset(tabuT, 0, sizeof(tabuT));
            iter = 0; lastImpIter = 0;
        }
    }
    printf("done E=%d bestE=%d iters=%lld restarts=%d\n", E, bestE, totalIter, restarts);
    return 0;
}
