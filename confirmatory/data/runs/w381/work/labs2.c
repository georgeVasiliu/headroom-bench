#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NM 256
static int n = 178;
static int a[NM + 2], C[NM + 2], R[NM + 2], S[NM + 2], tabuT[NM + 2];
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
    int tmp[NM + 2];
    memcpy(tmp, a, sizeof(int) * (n + 2));
    memcpy(a, bestA, sizeof(int) * (n + 2));
    FILE *f = fopen("/work/best_tmp.txt", "w");
    if (f) { printSeq(f); fclose(f); rename("/work/best_tmp.txt", outPath); }
    memcpy(a, tmp, sizeof(int) * (n + 2));
    printf("NEWBEST E=%d score=%lld\n", bestE, (long long)15842000000LL / bestE);
    fflush(stdout);
}

static void loadBest(void) {
    FILE *f = fopen(outPath, "r");
    if (!f) return;
    char buf[4096];
    int len = 0, ch;
    while ((ch = fgetc(f)) != EOF) {
        if (ch == '+' || ch == '-') buf[len++] = (char)ch;
        if (len >= n) break;
    }
    fclose(f);
    if (len == n) {
        for (int i = 1; i <= n; i++) a[i] = buf[i - 1] == '+' ? 1 : -1;
        computeAll();
        if (bestE == 0 || E < bestE) { bestE = E; memcpy(bestA, a, sizeof(int) * (n + 2)); }
    }
}

/* full-neighborhood delta evaluation; returns index of best move, stores delta */
static inline int evalNeighborhood(long long iter, long long *outD) {
    for (int i = 1; i <= n; i++) { R[i] = 0; S[i] = 0; }
    for (int d = 1; d < n; d++) {
        const int cd = C[d];
        const int nd = n - d;
        for (int i = 1; i <= nd; i++) R[i] += cd * a[i + d];
        for (int i = d + 1; i <= n; i++) R[i] += cd * a[i - d];
        for (int i = d + 1; i <= nd; i++) S[i] += a[i + d] * a[i - d];
    }
    int bi = -1;
    long long bd = 1LL << 60;
    for (int i = 1; i <= n; i++) {
        int lo = i - 1 < n - i ? i - 1 : n - i;
        int cnt = (lo + S[i]) >> 1;
        int u = 2 * i - n - 1; if (u < 0) u = -u;
        long long d = -4LL * a[i] * R[i] + 4LL * u + 16LL * (long long)cnt;
        if (tabuT[i] > iter && E + d >= bestE) continue;
        if (d < bd) { bd = d; bi = i; }
    }
    if (bi < 0) {
        for (int i = 1; i <= n; i++) {
            int lo = i - 1 < n - i ? i - 1 : n - i;
            int cnt = (lo + S[i]) >> 1;
            int u = 2 * i - n - 1; if (u < 0) u = -u;
            long long d = -4LL * a[i] * R[i] + 4LL * u + 16LL * (long long)cnt;
            if (d < bd) { bd = d; bi = i; }
        }
    }
    *outD = bd;
    return bi;
}

int main(int argc, char **argv) {
    double tlimit = argc > 1 ? atof(argv[1]) : 10.0;
    int tenureBase = argc > 2 ? atoi(argv[2]) : 10;
    int perturb = argc > 3 ? atoi(argv[3]) : 3;
    unsigned long long seed = argc > 4 ? (unsigned long long)atoll(argv[4]) : 12345ULL;
    if (argc > 5) outPath = argv[5];
    if (argc > 6) n = atoi(argv[6]);
    long long stallF = argc > 7 ? atoll(argv[7]) : 40;
    rs = seed * 2654435761ULL + 88172645463325252ULL;
    if (!rs) rs = 1;

    bestE = 0;
    loadBest();

    double t0 = cpuNow();
    long long iter = 0, totalIter = 0;
    int restarts = 0;

    for (int i = 1; i <= n; i++) a[i] = (rnd() & 1) ? 1 : -1;
    computeAll();
    if (bestE == 0 || E < bestE) { bestE = E; memcpy(bestA, a, sizeof(int) * (n + 2)); saveBest(); }

    memset(tabuT, 0, sizeof(tabuT));
    long long lastImpIter = 0;

    while (cpuNow() - t0 < tlimit) {
        long long bd;
        int p = evalNeighborhood(iter, &bd);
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
            lastImpIter = iter;
        }
        if (stallF > 0 && iter - lastImpIter > stallF * n + 200) {
            restarts++;
            if (perturb > 0 && bestE > 0) {
                memcpy(a, bestA, sizeof(int) * (n + 2));
                int np = perturb; if (np < 0) np = 1 + (int)(rnd() % (unsigned)(n/6));
                for (int t = 0; t < np; t++) { int q = 1 + (int)(rnd() % (unsigned)n); a[q] = -a[q]; }
            } else {
                for (int i = 1; i <= n; i++) a[i] = (rnd() & 1) ? 1 : -1;
            }
            computeAll();
            memset(tabuT, 0, sizeof(tabuT));
            iter = 0; lastImpIter = 0;
        }
    }
    { int chk=0; for(int k=1;k<n;k++){int c=0;for(int i=1;i+k<=n;i++)c+=a[i]*a[i+k]; chk+=c*c;} printf("done E=%d chk=%d bestE=%d iters=%lld restarts=%d\n", E, chk, bestE, totalIter, restarts); }
    return 0;
}
