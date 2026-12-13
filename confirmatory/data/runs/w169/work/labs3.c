#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 512
#define TBITS 22
#define TSIZE (1u << TBITS)

static int n = 178;
static short A[3 * MAXN];
static int C[MAXN];
static long long E;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void) {
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
    return rs;
}
static inline int rndint(int m) { return (int)(rnd() % (unsigned long long)m); }

static int deltaArr[MAXN];
static short bestA[MAXN];
static long long bestE, runBest;
static long long iter;

static unsigned long long Rbit[MAXN];
static unsigned long long hcur;
static unsigned long long *tabKey;   /* stored hash */
static long long *tabIter;           /* insertion iteration */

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

static inline void scanAll(void) {
    for (int j = 0; j < n; j++) {
        int s = 0, q = 0;
        const short *pl = A + MAXN + j;
        for (int k = 1; k < n; k++) {
            int t = pl[-k] + pl[k];
            s += C[k] * t;
            q += t * t;
        }
        deltaArr[j] = 4 * (q - A[MAXN + j] * s);
    }
}

static inline void flip(int j) {
    int aj = A[MAXN + j];
    short *pl = A + MAXN + j;
    for (int k = 1; k < n; k++) C[k] += -2 * aj * (pl[-k] + pl[k]);
    A[MAXN + j] = (short)(-aj);
    E += deltaArr[j];
    hcur ^= Rbit[j];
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
    /* args: seed seconds L n */
    long long seed = atoi(argv[1]);
    long long seconds = atoll(argv[2]);
    long long L = atoll(argv[3]);
    long long stall = (argc > 5) ? atoll(argv[5]) : 400000;
    if (argc > 4) n = atoi(argv[4]);

    rs ^= (unsigned long long)seed * 0x9E3779B97F4A7C15ULL;
    for (int i = 0; i < 100; i++) rnd();
    for (int i = 0; i < n; i++) Rbit[i] = rnd();

    tabKey = malloc(sizeof(unsigned long long) * TSIZE);
    tabIter = malloc(sizeof(long long) * TSIZE);
    memset(tabKey, 0, sizeof(unsigned long long) * TSIZE);
    for (unsigned i = 0; i < TSIZE; i++) tabIter[i] = -1000000000LL;

    bestE = 1LL << 60;
    if (loadBest()) { bestE = E; memcpy(bestA, A + MAXN, sizeof(short) * n); }

    memset(A, 0, sizeof A);
    for (int i = 0; i < n; i++) A[MAXN + i] = (short)((rnd() & 1) ? 1 : -1);
    if (bestE < (1LL << 60) && (rnd() & 1)) {
        memcpy(A + MAXN, bestA, sizeof(short) * n);
        int k = 1 + n / 8 + rndint(n / 8);
        for (int i = 0; i < k; i++) { int j = rndint(n); A[MAXN + j] = (short)-A[MAXN + j]; }
    }
    computeAll();
    computeHash();

    clock_t t0 = clock();
    iter = 0;
    runBest = E;
    long long sinceImp = 0, kicks = 0;

    for (;;) {
        if ((iter & 255) == 0) {
            double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
            if (el > seconds) break;
        }
        scanAll();
        int bestj = -1, bestd = 1 << 30, ties = 0;
        int fbJ = -1, fbD = 1 << 30, fbTies = 0;
        for (int j = 0; j < n; j++) {
            int d = deltaArr[j];
            unsigned long long h = hcur ^ Rbit[j];
            if (isTabu(h, iter, L)) {
                if (E + d < bestE) { /* aspiration */ }
                else {
                    if (d < fbD) { fbD = d; fbJ = j; fbTies = 1; }
                    else if (d == fbD) { fbTies++; if (rndint(fbTies) == 0) fbJ = j; }
                    continue;
                }
            }
            if (d < bestd) { bestd = d; bestj = j; ties = 1; }
            else if (d == bestd) { ties++; if (rndint(ties) == 0) bestj = j; }
        }
        if (bestj < 0) bestj = fbJ;
        if (bestj < 0) bestj = rndint(n);
        flip(bestj);
        insertSol(hcur, iter);
        iter++;
        if (E < runBest) runBest = E;
        if (E < bestE) {
            bestE = E; memcpy(bestA, A + MAXN, sizeof(short) * n); saveBest(); sinceImp = 0;
        } else sinceImp++;
        if (sinceImp > stall) {
            memcpy(A + MAXN, bestA, sizeof(short) * n);
            int k = 1 + n / 8 + rndint(n / 8);
            for (int i = 0; i < k; i++) { int j = rndint(n); A[MAXN + j] = (short)-A[MAXN + j]; }
            computeAll();
            computeHash();
            sinceImp = 0; kicks++;
        }
    }
    double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
    fprintf(stderr, "SAW n=%d L=%lld iters=%lld (%.0f/s) kicks=%lld runBest=%lld bestE=%lld F=%.4f el=%.1f\n",
            n, L, iter, iter / el, kicks, runBest, bestE, (double)n * n / (2.0 * bestE), el);
    return 0;
}
