#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NM 256
static int n = 178, mid = 90;
static int a[NM + 2], C[NM + 2], R[NM + 2], S[NM + 2], tabuT[NM + 2];
static int E;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static double cpuNow(void) { struct timespec t; clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t); return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec; }
static void setDerived(void) { for (int i = 1; i <= mid - 1; i++) if (mid + i <= n) a[mid + i] = ((i & 1) ? -1 : 1) * a[mid - i]; }
static void computeAll(void) {
    for (int k = 1; k < n; k++) { int c = 0; for (int i = 1; i + k <= n; i++) c += a[i] * a[i + k]; C[k] = c; }
    E = 0; for (int k = 1; k < n; k++) E += C[k] * C[k];
}
static int bruteE(void) { int e = 0; for (int k = 1; k < n; k++) { int c = 0; for (int i = 1; i + k <= n; i++) c += a[i] * a[i + k]; e += c * c; } return e; }
static void printSeq(FILE *f) { for (int i = 1; i <= n; i++) fputc(a[i] > 0 ? '+' : '-', f); fputc('\n', f); }
static int bestE = 0, bestA[NM + 2];
static const char *outPath = "/work/best.txt";
static void saveBest(void) {
    int tmp[NM + 2];
    memcpy(tmp, a, sizeof(int) * (n + 2)); memcpy(a, bestA, sizeof(int) * (n + 2));
    FILE *f = fopen("/work/best_tmp.txt", "w");
    if (f) { printSeq(f); fclose(f); rename("/work/best_tmp.txt", outPath); }
    memcpy(a, tmp, sizeof(int) * (n + 2));
    printf("NEWBEST E=%d score=%lld\n", bestE, (long long)15842000000LL / bestE); fflush(stdout);
}
static void loadBest(void) {
    FILE *f = fopen(outPath, "r");
    if (!f) return;
    char buf[4096]; int len = 0, ch;
    while ((ch = fgetc(f)) != EOF) { if (ch == '+' || ch == '-') buf[len++] = (char)ch; if (len >= n) break; }
    fclose(f);
    if (len == n) {
        for (int i = 1; i <= n; i++) a[i] = buf[i - 1] == '+' ? 1 : -1;
        computeAll();
        if (bestE == 0 || E < bestE) { bestE = E; memcpy(bestA, a, sizeof(int) * (n + 2)); }
    }
}
static inline int sk(int p, int k) { int s = 0; if (p + k <= n) s += a[p + k]; if (p - k >= 1) s += a[p - k]; return s; }
static inline int altsum(int lo, int hi) { if (hi < lo) return 0; int cnt = hi - lo + 1; int first = (lo & 1) ? -1 : 1; return (cnt & 1) ? first : 0; }

/* evaluate all free-bit moves; R,S needed only at free positions (identities used for partners) */
static void evalAll(long long iter, int *bpOut, int *bqOut, long long *bdOut) {
    for (int i = 1; i <= n; i++) { R[i] = 0; S[i] = 0; }
    for (int d = 1; d < n; d++) {
        const int cd = C[d], nd = n - d;
        for (int i = 1; i <= nd; i++) R[i] += cd * a[i + d];
        for (int i = d + 1; i <= n; i++) R[i] += cd * a[i - d];
        for (int i = d + 1; i <= nd; i++) S[i] += a[i + d] * a[i - d];
    }
    int bp = -1, bq = 0;
    long long bd = 1LL << 60;
    for (int p = 1; p <= mid; p++) {
        int q = (p == mid || 2 * mid - p > n) ? 0 : 2 * mid - p;
        int lo = (p - 1 < n - p) ? p - 1 : n - p;
        int cntp = (lo + S[p]) >> 1;
        int up = 2 * p - n - 1; if (up < 0) up = -up;
        long long d = -4LL * a[p] * R[p] + 4LL * up + 16LL * cntp;
        if (q) {
            int lo2 = (q - 1 < n - q) ? q - 1 : n - q;
            int cntq = (lo2 + S[q]) >> 1;
            int uq = 2 * q - n - 1; if (uq < 0) uq = -uq;
            d += -4LL * a[q] * R[q] + 4LL * uq + 16LL * cntq;
            int D = q - p;
            long long X = (long long)C[D] - (long long)a[p] * a[q] + altsum(p + 1, n) + altsum(2, p - 1);
            d += 8LL * a[p] * a[q] * X;
            long long gD = -2LL * (a[p] * sk(p, D) + a[q] * sk(q, D));
            d += 8LL * a[p] * a[q] * C[D] + 8LL * a[p] * a[q] * gD + 16;
        }
        if (tabuT[p] > iter && E + d >= bestE) continue;
        if (d < bd) { bd = d; bp = p; bq = q; }
    }
    *bpOut = bp; *bqOut = bq; *bdOut = bd;
}

static int dC[NM + 2];
static void applyMove(int p, int q, long long bd) {
    int ap = a[p], aq = q ? a[q] : 0;
    for (int k = 1; k < n; k++) dC[k] = -2 * (ap * sk(p, k) + (q ? aq * sk(q, k) : 0));
    if (q) dC[q - p] += 4 * ap * aq;
    a[p] = -ap; if (q) a[q] = -aq;
    for (int k = 1; k < n; k++) C[k] += dC[k];
    E += (int)bd;
}

/* elite pool */
#define EP 10
static int elE[EP], elA[EP][NM + 2], nelite = 0;
static void insertElite(void) {
    for (int i = 0; i < nelite; i++) if (elE[i] == E) return; /* dup by energy (cheap) */
    if (nelite < EP) {
        elE[nelite] = E; memcpy(elA[nelite], a, sizeof(int) * (n + 2)); nelite++;
        /* sort ascending by energy */
        for (int i = nelite - 1; i > 0 && elE[i] < elE[i - 1]; i--) {
            int t = elE[i]; elE[i] = elE[i - 1]; elE[i - 1] = t;
            memcpy(dC, elA[i], sizeof(int) * (n + 2)); memcpy(elA[i], elA[i - 1], sizeof(int) * (n + 2)); memcpy(elA[i - 1], dC, sizeof(int) * (n + 2));
        }
    } else if (E < elE[EP - 1]) {
        elE[EP - 1] = E; memcpy(elA[EP - 1], a, sizeof(int) * (n + 2));
        for (int i = EP - 1; i > 0 && elE[i] < elE[i - 1]; i--) {
            int t = elE[i]; elE[i] = elE[i - 1]; elE[i - 1] = t;
            memcpy(dC, elA[i], sizeof(int) * (n + 2)); memcpy(elA[i], elA[i - 1], sizeof(int) * (n + 2)); memcpy(elA[i - 1], dC, sizeof(int) * (n + 2));
        }
    }
}

int main(int argc, char **argv) {
    double tlimit = argc > 1 ? atof(argv[1]) : 10.0;
    int tenureBase = argc > 2 ? atoi(argv[2]) : 6;
    long long stall = argc > 3 ? atoll(argv[3]) : 8000;
    unsigned long long seed = argc > 4 ? (unsigned long long)atoll(argv[4]) : 12345ULL;
    if (argc > 5) outPath = argv[5];
    if (argc > 6) n = atoi(argv[6]);
    int crossPct = argc > 7 ? atoi(argv[7]) : 90;
    mid = (n + 2) / 2;
    rs = seed * 2654435761ULL + 88172645463325252ULL; if (!rs) rs = 1;
    bestE = 0; loadBest();

    double t0 = cpuNow();
    long long totalIter = 0, runIter;
    int runs = 0;
    int chkDone = 0;

    for (int i = 1; i <= mid; i++) a[i] = (rnd() & 1) ? 1 : -1;
    setDerived(); computeAll();
    if (bestE == 0 || E < bestE) { bestE = E; memcpy(bestA, a, sizeof(int) * (n + 2)); saveBest(); }
    insertElite();

    while (cpuNow() - t0 < tlimit) {
        /* choose start */
        if (nelite >= 2 && (int)(rnd() % 100) < crossPct) {
            int i1 = (int)(rnd() % (unsigned)nelite), i2 = (int)(rnd() % (unsigned)nelite);
            if (i1 == i2) i2 = (i2 + 1) % nelite;
            for (int i = 1; i <= mid; i++) a[i] = elA[i1][i] * ((rnd() & 1) ? 1 : 0) + elA[i2][i] * 0;
            for (int i = 1; i <= mid; i++) if (!a[i]) a[i] = elA[i2][i];
        } else {
            for (int i = 1; i <= mid; i++) a[i] = (rnd() & 1) ? 1 : -1;
        }
        setDerived(); computeAll();
        memset(tabuT, 0, sizeof(tabuT));
        runIter = 0;
        int runBest = E;
        while (runIter < stall) {
            int p, q; long long bd;
            evalAll(runIter, &p, &q, &bd);
            if (p < 0) { break; }
            applyMove(p, q, bd);
            if (totalIter < 400) { int bchk = bruteE(); if (bchk != E) { printf("SELFCHECK FAIL at %lld: E=%d brute=%d\n", totalIter, E, bchk); return 1; } }
            tabuT[p] = (int)(runIter + tenureBase + (int)(rnd() % (unsigned)(mid / 4 + 1)));
            runIter++; totalIter++;
            if (E < runBest) runBest = E;
            if (E < bestE) { bestE = E; memcpy(bestA, a, sizeof(int) * (n + 2)); saveBest(); }
        }
        runs++;
        /* insert the run's final state (or its best) */
        insertElite();
        if (cpuNow() - t0 >= tlimit) break;
    }
    { int chk = bruteE(); printf("done E=%d chk=%d bestE=%d iters=%lld runs=%d nelite=%d\n", E, chk, bestE, totalIter, runs, nelite); }
    return 0;
}
