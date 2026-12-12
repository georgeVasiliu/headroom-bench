#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 512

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
static long long bestE;
static long long iter;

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

static int tabu[MAXN];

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
    /* args: seed seconds tenureLo tenureHi mode stallIters n */
    long long seed = atoi(argv[1]);
    long long seconds = atoll(argv[2]);
    int tenureLo = atoi(argv[3]);
    int tenureHi = atoi(argv[4]);
    int mode = atoi(argv[5]);
    long long stallLimit = atoll(argv[6]);
    if (argc > 7) n = atoi(argv[7]);

    rs ^= (unsigned long long)seed * 0x9E3779B97F4A7C15ULL;
    for (int i = 0; i < 100; i++) rnd();

    bestE = 1LL << 60;
    if (loadBest()) { bestE = E; memcpy(bestA, A + MAXN, sizeof(short) * n); }

    /* random start */
    memset(A, 0, sizeof A);
    for (int i = 0; i < n; i++) A[MAXN + i] = (short)((rnd() & 1) ? 1 : -1);
    memset(tabu, 0, sizeof tabu);
    computeAll();

    clock_t t0 = clock();
    iter = 0;
    long long sinceImp = 0, kicks = 0;
    int running = 1;

    while (running) {
        if ((iter & 255) == 0) {
            double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
            if (el > seconds) break;
        }
        scanAll();
        int bestj = -1, bestd = 1 << 30, ties = 0;
        for (int j = 0; j < n; j++) {
            int d = deltaArr[j];
            if (mode == 0 && tabu[j] > iter && !(E + d < bestE)) continue;
            if (d < bestd) { bestd = d; bestj = j; ties = 1; }
            else if (d == bestd) { ties++; if (rndint(ties) == 0) bestj = j; }
        }
        if (bestj < 0) { bestj = rndint(n); }
        flip(bestj);
        tabu[bestj] = (int)(iter + tenureLo + rndint(tenureHi - tenureLo + 1));
        iter++;
        if (E < bestE) {
            bestE = E; memcpy(bestA, A + MAXN, sizeof(short) * n); saveBest(); sinceImp = 0;
        } else sinceImp++;

        if (mode == 1) {
            /* ILS: at local optimum (bestd>=0 means we just moved up) */
            if (bestd >= 0) {
                /* kick from current solution: flip k bits */
                int k = 2 + rndint(4);
                for (int i = 0; i < k; i++) {
                    int j = rndint(n);
                    A[MAXN + j] = (short)-A[MAXN + j];
                }
                computeAll();
            }
        } else if (sinceImp > stallLimit) {
            /* restart from best with a kick */
            memcpy(A + MAXN, bestA, sizeof(short) * n);
            computeAll();
            int k = 1 + n / 10 + rndint(n / 10);
            for (int i = 0; i < k; i++) {
                int j = rndint(n);
                A[MAXN + j] = (short)-A[MAXN + j];
            }
            computeAll();
            memset(tabu, 0, sizeof tabu);
            sinceImp = 0; kicks++;
        }
    }
    double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
    fprintf(stderr, "mode=%d n=%d ten=%d-%d iters=%lld (%.0f/s) kicks=%lld bestE=%lld F=%.4f el=%.1f\n",
            mode, n, tenureLo, tenureHi, iter, iter / el, kicks, bestE, (double)n * n / (2.0 * bestE), el);
    return 0;
}
