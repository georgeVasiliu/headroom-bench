#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* skew-symmetric length (n+1) truncated to n : free bits 1..mid (mid=(n+2)/2) */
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
    for (int i = 1; i <= mid - 1; i++) {
        if (mid + i <= n) a[mid + i] = ((i & 1) ? -1 : 1) * a[mid - i];
    }
}

static int energyNow(void) {
    int e = 0;
    for (int k = 1; k < n; k++) {
        int c = 0;
        for (int i = 1; i + k <= n; i++) c += a[i] * a[i + k];
        e += c * c;
    }
    return e;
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

static void printSeq(FILE *f) { for (int i = 1; i <= n; i++) fputc(a[i] > 0 ? '+' : '-', f); fputc('\n', f); }

static int bestE = 0, bestA[NM + 2];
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
    char buf[4096]; int len = 0, ch;
    while ((ch = fgetc(f)) != EOF) { if (ch == '+' || ch == '-') buf[len++] = (char)ch; if (len >= n) break; }
    fclose(f);
    if (len == n) {
        for (int i = 1; i <= n; i++) a[i] = buf[i - 1] == '+' ? 1 : -1;
        computeAll();
        if (bestE == 0 || E < bestE) { bestE = E; memcpy(bestA, a, sizeof(int) * (n + 2)); }
    }
}

/* helper for verification: s_k(p) */
static inline int sk(int p, int k) {
    int s = 0;
    if (p + k <= n) s += a[p + k];
    if (p - k >= 1) s += a[p - k];
    return s;
}

int main(int argc, char **argv) {
    int mode = argc > 1 ? atoi(argv[1]) : 0;  /* 1 = verify mode */
    if (mode == 1) {
        /* verify: for random skew-derived sequences, dE for each free move by formula vs brute force */
        rs = 12345;
        for (int trial = 0; trial < 200; trial++) {
            for (int i = 1; i <= mid; i++) a[i] = (rnd() & 1) ? 1 : -1;
            setDerived();
            computeAll();
            int E0 = E;
            /* R,S */
            for (int i = 1; i <= n; i++) { R[i] = 0; S[i] = 0; }
            for (int d = 1; d < n; d++) {
                int cd = C[d], nd = n - d;
                for (int i = 1; i <= nd; i++) R[i] += cd * a[i + d];
                for (int i = d + 1; i <= n; i++) R[i] += cd * a[i - d];
                for (int i = d + 1; i <= nd; i++) S[i] += a[i + d] * a[i - d];
            }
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
                    /* cross term: X = sum_k s_k(p) s_k(q) computed brute force */
                    long long X = 0;
                    for (int k = 1; k < n; k++) X += (long long)sk(p, k) * sk(q, k);
                    /* O(1) prediction */
                    int D = q - p;
                    long long Xf = 0;
                    /* sum_{j=1}^{n-D} a_j a_{j+D} == C[D]  (since n-D = 2p-2 here) */
                    Xf += C[D] - (long long)a[p]*a[q];
                    for (int j = p + 1; j <= n; j++) Xf += ((j & 1) ? -1 : 1);
                    for (int j = 2; j <= p - 1; j++) Xf += ((j & 1) ? -1 : 1);
                    if (Xf != X) { printf("X MISMATCH p=%d X=%lld Xf=%lld\n", p, X, Xf); return 1; }
                    d += 8LL * a[p] * a[q] * X;
                    /* degenerate correction: term with both endpoints flipped at k=D */
                    {
                        int D2 = q - p;
                        long long gD = -2LL * (a[p] * sk(p, D2) + a[q] * sk(q, D2));
                        d += 8LL * a[p] * a[q] * C[D2] + 8LL * a[p] * a[q] * gD + 16;
                    }
                }
                a[p] = -a[p]; if (q) a[q] = -a[q];
                int E1 = energyNow();
                a[p] = -a[p]; if (q) a[q] = -a[q];
                if (E1 - E0 != (int)d) { printf("dE MISMATCH trial=%d p=%d q=%d d=%lld actual=%d\n", trial, p, q, d, E1 - E0); return 1; }
            }
        }
        printf("verify OK\n");
        return 0;
    }
    return 0;
}
