#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 512
#define TBITS 21
#define TSIZE (1u << TBITS)

static int n = 178, m = 89;
static short A[3 * MAXN];   /* padded */
static int C[MAXN];
static long long E;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void) {
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
    return rs;
}
static inline int rndint(int mm) { return (int)(rnd() % (unsigned long long)mm); }

static int deltaArr[MAXN];
static short bestA[MAXN];
static long long bestE, runBest;
static long long iter;

static unsigned long long Rbit[MAXN], hcur;
static unsigned long long *tabKey;
static long long *tabIter;

static void computeAll(void) {
    long long e = 0;
    for (int k = 1; k < n; k++) {
        int c = 0;
        for (int i = 0; i + k < n; i++) c += A[MAXN + i] * A[MAXN + i + k];
        C[k] = c;
        e += (long long)c * c;
    }
    E = e;
}

/* delta of flipping positions p and q (q may equal p for single flip) */
static inline int pairDelta(int p, int q, int *dk) {
    int ap = A[MAXN + p], aq = A[MAXN + q];
    int d = q - p; if (d < 0) d = -d;
    const short *pp = A + MAXN + p, *pq = A + MAXN + q;
    long long dE = 0;
    for (int k = 1; k < n; k++) {
        int v = -2 * ap * (pp[-k] + pp[k]) - 2 * aq * (pq[-k] + pq[k]);
        if (k == d) v += 4 * ap * aq;
        dk[k] = v;
        dE += 2 * C[k] * v + v * v;
    }
    return (int)dE;
}

static inline void applyMove(int p, int q, int *dk) {
    for (int k = 1; k < n; k++) C[k] += dk[k];
    A[MAXN + p] = (short)-A[MAXN + p];
    if (q != p) A[MAXN + q] = (short)-A[MAXN + q];
    hcur ^= Rbit[p];
    if (q != p) hcur ^= Rbit[q];
}

static void saveBest(void) {
    FILE *f = fopen("/work/best.txt", "w");
    for (int i = 0; i < n; i++) fputc(bestA[i] > 0 ? '+' : '-', f);
    fputc('\n', f);
    fclose(f);
    FILE *g = fopen("/work/bestE.txt", "w");
    fprintf(g, "%lld\n", bestE);
    fclose(g);
}

static void computeHash(void) {
    hcur = 0;
    for (int i = 0; i < n; i++) if (A[MAXN + i] < 0) hcur ^= Rbit[i];
}
static void insertSol(unsigned long long h, long long it) {
    unsigned idx = (unsigned)(h ^ (h >> 32)) & (TSIZE - 1);
    tabKey[idx] = h; tabIter[idx] = it;
}
static int isTabu(unsigned long long h, long long it, long long L) {
    unsigned idx = (unsigned)(h ^ (h >> 32)) & (TSIZE - 1);
    if (tabKey[idx] == h && it - tabIter[idx] < L) return 1;
    return 0;
}

static int loadBest(void) {
    FILE *g = fopen("/work/best.txt", "r");
    if (!g) return 0;
    char buf[4 * MAXN];
    int cnt = 0;
    if (fgets(buf, sizeof buf, g)) {
        memset(A, 0, sizeof A);
        for (char *p = buf; *p && cnt < n; p++) {
            if (*p == '+') A[MAXN + cnt++] = 1;
            else if (*p == '-') A[MAXN + cnt++] = -1;
        }
    }
    fclose(g);
    if (cnt != n) return 0;
    computeAll();
    return 1;
}

int main(int argc, char **argv) {
    long long seed = atoi(argv[1]);
    long long seconds = atoll(argv[2]);
    long long L = atoll(argv[3]);
    int useBestStart = (argc > 4) ? atoi(argv[4]) : 0;
    if (argc > 5) n = atoi(argv[5]);
    m = n / 2;

    rs ^= (unsigned long long)seed * 0x9E3779B97F4A7C15ULL;
    for (int i = 0; i < 100; i++) rnd();
    for (int i = 0; i < n; i++) Rbit[i] = rnd();

    tabKey = malloc(sizeof(unsigned long long) * TSIZE);
    tabIter = malloc(sizeof(long long) * TSIZE);
    memset(tabKey, 0, sizeof(unsigned long long) * TSIZE);
    for (unsigned i = 0; i < TSIZE; i++) tabIter[i] = -1000000000LL;

    bestE = 1LL << 60;
    int loaded = loadBest();
    if (loaded) { bestE = E; memcpy(bestA, A + MAXN, sizeof(short) * n); }

    /* build skew-symmetric random start: free vars are positions 0..m-1 */
    memset(A, 0, sizeof A);
    for (int i = 0; i < m; i++) A[MAXN + i] = (short)((rnd() & 1) ? 1 : -1);
    for (int j = m; j < n; j++) {
        int sgn = ((j - m + 1) & 1) ? -1 : 1;   /* a[j] = (-1)^{j-m+1} a[n-1-j] */
        A[MAXN + j] = (short)(sgn * A[MAXN + n - 1 - j]);
    }
    computeAll();
    computeHash();
    if (useBestStart && loaded) {
        /* use bestA as start if it is skew-symmetric; else convert by symmetrizing */
        memcpy(A + MAXN, bestA, sizeof(short) * n);
        computeAll();
        computeHash();
    }

    if (argc > 6 && argv[6][0]=='v') {
        /* verification: random moves, compare E and C with brute force */
        int dk2[MAXN];
        for (int trial = 0; trial < 300; trial++) {
            int i = rndint(m), q = n-1-i;
            int d = pairDelta(i, q, dk2);
            long long Eold = E;
            applyMove(i, q, dk2);
            long long Eref; { int Cs[MAXN]; memcpy(Cs, C, sizeof C);
              computeAll(); Eref = E; memcpy(C, Cs, sizeof C); }
            if (Eref != Eold + d) { printf("DELTA MISMATCH %lld vs %lld\n", Eref, Eold + d); return 1; }
            E = Eref;
            for (int k = 2; k < n; k += 2) if (C[k] != 0) { printf("SKEW VIOLATION k=%d C=%d\n", k, C[k]); return 1; }
        }
        printf("pair delta + skew OK  E=%lld F=%.4f\n", E, (double)n*n/(2.0*E));
        return 0;
    }
    clock_t t0 = clock();
    iter = 0;
    runBest = E;
    long long sinceImp = 0, kicks = 0;
    int dk[MAXN];

    for (;;) {
        if ((iter & 127) == 0) {
            double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
            if (el > seconds) break;
        }
        /* scan all m pair-moves */
        int bestj = -1, bestd = 1 << 30, ties = 0;
        int fbJ = -1, fbD = 1 << 30, fbTies = 0;
        for (int i = 0; i < m; i++) {
            int q = n - 1 - i;
            int d = pairDelta(i, q, dk);
            unsigned long long h = hcur ^ Rbit[i] ^ Rbit[q];
            if (isTabu(h, iter, L) && !(E + d < bestE)) {
                if (d < fbD) { fbD = d; fbJ = i; fbTies = 1; }
                else if (d == fbD) { fbTies++; if (rndint(fbTies) == 0) fbJ = i; }
                continue;
            }
            if (d < bestd) { bestd = d; bestj = i; ties = 1; }
            else if (d == bestd) { ties++; if (rndint(ties) == 0) bestj = i; }
        }
        if (bestj < 0) bestj = fbJ;
        if (bestj < 0) bestj = rndint(m);
        pairDelta(bestj, n - 1 - bestj, dk);
        applyMove(bestj, n - 1 - bestj, dk);
        insertSol(hcur, iter);
        iter++;
        if (E < runBest) runBest = E;
        if (E < bestE) {
            bestE = E; memcpy(bestA, A + MAXN, sizeof(short) * n); saveBest(); sinceImp = 0;
        } else sinceImp++;
        if (sinceImp > 300000) {
            /* restart: random skew solution */
            memset(A, 0, sizeof A);
            for (int i = 0; i < m; i++) A[MAXN + i] = (short)((rnd() & 1) ? 1 : -1);
            for (int j = m; j < n; j++) {
                int sgn = ((j - m + 1) & 1) ? -1 : 1;
                A[MAXN + j] = (short)(sgn * A[MAXN + n - 1 - j]);
            }
            computeAll(); computeHash();
            sinceImp = 0; kicks++;
        }
    }
    double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
    fprintf(stderr, "SKEW n=%d L=%lld iters=%lld (%.0f/s) kicks=%lld runBest=%lld bestE=%lld F=%.4f el=%.1f\n",
            n, L, iter, iter / el, kicks, runBest, bestE, (double)n * n / (2.0 * bestE), el);
    return 0;
}
