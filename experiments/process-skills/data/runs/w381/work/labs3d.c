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
static double cpuNow(void) {
    struct timespec t;
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}
static void setDerived(void) {
    for (int i = 1; i <= mid - 1; i++) if (mid + i <= n) a[mid + i] = ((i & 1) ? -1 : 1) * a[mid - i];
}
static void computeAll(void) {
    for (int k = 1; k < n; k++) { int c = 0; for (int i = 1; i + k <= n; i++) c += a[i] * a[i + k]; C[k] = c; }
    E = 0; for (int k = 1; k < n; k++) E += C[k] * C[k];
}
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
static inline int sk(int p, int k) {
    int s = 0;
    if (p + k <= n) s += a[p + k];
    if (p - k >= 1) s += a[p - k];
    return s;
}
/* deterministic reflection sums: sum_{j=lo}^{hi} (-1)^j  (j in 2..n) */
static inline int altsum(int lo, int hi) {   /* sum (-1)^j for j=lo..hi */
    if (hi < lo) return 0;
    int cnt = hi - lo + 1;
    int first = (lo & 1) ? -1 : 1;
    if (cnt & 1) return first;
    return 0;
}

int main(int argc, char **argv) {
    double tlimit = argc > 1 ? atof(argv[1]) : 10.0;
    int tenureBase = argc > 2 ? atoi(argv[2]) : 6;
    int perturb = argc > 3 ? atoi(argv[3]) : 3;
    unsigned long long seed = argc > 4 ? (unsigned long long)atoll(argv[4]) : 12345ULL;
    if (argc > 5) outPath = argv[5];
    if (argc > 6) n = atoi(argv[6]);
    long long stallF = argc > 7 ? atoll(argv[7]) : 40;
    int dbg = argc > 8 ? atoi(argv[8]) : 0;
    mid = (n + 2) / 2;


    rs = seed * 2654435761ULL + 88172645463325252ULL; if (!rs) rs = 1;
    bestE = 0; loadBest();

    double t0 = cpuNow();
    long long iter = 0, totalIter = 0; int restarts = 0;

    for (int i = 1; i <= mid; i++) a[i] = (rnd() & 1) ? 1 : -1;
    setDerived(); computeAll();
    if (bestE == 0 || E < bestE) { bestE = E; memcpy(bestA, a, sizeof(int) * (n + 2)); saveBest(); }
    memset(tabuT, 0, sizeof(tabuT));
    long long lastImpIter = 0;
    int dC[NM + 2];

    while (cpuNow() - t0 < tlimit) {
        for (int i = 1; i <= mid; i++) { R[i] = 0; S[i] = 0; }
        for (int d = 1; d < n; d++) {
            const int cd = C[d], nd = n - d;
            int lim = nd < mid ? nd : mid;
            for (int i = 1; i <= lim; i++) R[i] += cd * a[i + d];
            int lo2 = d + 1, hi2 = n < mid ? n : mid;
            for (int i = lo2; i <= hi2; i++) R[i] += cd * a[i - d];
            for (int i = lo2; i <= lim; i++) S[i] += a[i + d] * a[i - d];
        }
        if (dbg && totalIter == 0) {
            for (int p = 1; p <= mid; p++) {
                int q = (p == mid || 2 * mid - p > n) ? 0 : 2 * mid - p;
                int lo = (p - 1 < n - p) ? p - 1 : n - p;
                int cntp = (lo + S[p]) >> 1;
                int up = 2 * p - n - 1; if (up < 0) up = -up;
                long long d = -4LL * a[p] * R[p] + 4LL * up + 16LL * cntp;
                long long d1 = d;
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
                    /* brute force */
                    a[p] = -a[p]; a[q] = -a[q];
                    int E1 = 0; for (int k = 1; k < n; k++) { int c = 0; for (int i2 = 1; i2 + k <= n; i2++) c += a[i2] * a[i2 + k]; E1 += c * c; }
                    a[p] = -a[p]; a[q] = -a[q];
                    if (E1 - E != (int)d) printf("p=%d q=%d d=%lld d1=%lld X=%lld R=%d,%d S=%d,%d brute=%d\n", p, q, d, d1, X, R[p], R[q], S[p], S[q], E1 - E);
                } else {
                    a[p] = -a[p];
                    int E1 = 0; for (int k = 1; k < n; k++) { int c = 0; for (int i2 = 1; i2 + k <= n; i2++) c += a[i2] * a[i2 + k]; E1 += c * c; }
                    a[p] = -a[p];
                    if (E1 - E != (int)d) printf("single p=%d d=%lld brute=%d\n", p, d, E1 - E);
                }
            }
            return 1;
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
                long long X = (long long)C[D] - (long long)a[p] * a[q]
                              + altsum(p + 1, n) + altsum(2, p - 1);
                d += 8LL * a[p] * a[q] * X;
                long long gD = -2LL * (a[p] * sk(p, D) + a[q] * sk(q, D));
                d += 8LL * a[p] * a[q] * C[D] + 8LL * a[p] * a[q] * gD + 16;
            }
            if (tabuT[p] > iter && E + d >= bestE) continue;
            if (d < bd) { bd = d; bp = p; bq = q; }
        }
        if (bp < 0) {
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
                    long long X = (long long)C[D] - (long long)a[p] * a[q]
                                  + altsum(p + 1, n) + altsum(2, p - 1);
                    d += 8LL * a[p] * a[q] * X;
                    long long gD = -2LL * (a[p] * sk(p, D) + a[q] * sk(q, D));
                    d += 8LL * a[p] * a[q] * C[D] + 8LL * a[p] * a[q] * gD + 16;
                }
                if (d < bd) { bd = d; bp = p; bq = q; }
            }
        }
        /* apply */
        int p = bp, q = bq;
        int ap = a[p], aq = q ? a[q] : 0;
        for (int k = 1; k < n; k++) {
            int g = -2 * (ap * sk(p, k) + (q ? aq * sk(q, k) : 0));
            dC[k] = g;
        }
        if (q) { int D = q - p; dC[D] += 4 * ap * aq; }
        a[p] = -ap; if (q) a[q] = -aq;
        for (int k = 1; k < n; k++) C[k] += dC[k];
        E += (int)bd;
        if (dbg) {
            int chk = 0; int Cchk[NM+2];
            for (int k = 1; k < n; k++) { int c = 0; for (int i = 1; i + k <= n; i++) c += a[i] * a[i + k]; Cchk[k] = c; chk += c * c; }
            if (chk != E) {
                printf("MISMATCH iter=%lld p=%d q=%d bd=%lld E=%d chk=%d\n", totalIter, p, q, bd, E, chk);
                for (int k = 1; k < n; k++) if (Cchk[k] != C[k]) { printf("  first C diff k=%d C=%d chk=%d\n", k, C[k], Cchk[k]); break; }
                for (int i = 1; i <= n; i++) printf("%d", a[i]>0); printf("\n");
                return 1;
            }
        }
        tabuT[p] = (int)(iter + tenureBase + (int)(rnd() % (unsigned)(mid / 4 + 1)));
        iter++; totalIter++;
        if (E < bestE) { bestE = E; memcpy(bestA, a, sizeof(int) * (n + 2)); saveBest(); lastImpIter = iter; }
        if (stallF > 0 && iter - lastImpIter > stallF * mid + 200) {
            restarts++;
            if (perturb > 0 && bestE > 0) {
                memcpy(a, bestA, sizeof(int) * (n + 2));
                int np = perturb; if (np < 0) np = 1 + (int)(rnd() % (unsigned)(mid / 6 + 1));
                for (int t = 0; t < np; t++) {
                    int pp = 1 + (int)(rnd() % (unsigned)mid);
                    int qq = (pp == mid || 2 * mid - pp > n) ? 0 : 2 * mid - pp;
                    a[pp] = -a[pp]; if (qq) a[qq] = -a[qq];
                }
            } else {
                for (int i = 1; i <= mid; i++) a[i] = (rnd() & 1) ? 1 : -1;
                setDerived();
            }
            computeAll(); memset(tabuT, 0, sizeof(tabuT));
            iter = 0; lastImpIter = 0;
        }
    }
    { int chk = 0; for (int k = 1; k < n; k++) { int c = 0; for (int i = 1; i + k <= n; i++) c += a[i] * a[i + k]; chk += c * c; }
      printf("done E=%d chk=%d bestE=%d iters=%lld restarts=%d\n", E, chk, bestE, totalIter, restarts); }
    return 0;
}
