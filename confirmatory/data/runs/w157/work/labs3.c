#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 256
static int N = 178;
static int a[MAXN];
static int C[MAXN];
static int pad[3 * MAXN + 8];
#define PB (pad + MAXN + 2)

static unsigned long long rs;
static inline unsigned long long rnd(void) {
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
    return rs;
}
static inline int rndint(int n) { return (int)(rnd() % (unsigned)n); }

static long long E;
static int bestA[MAXN];
static long long bestE = (long long)1 << 60;
static const char *outpath = "best.txt";

static double cpu_now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static void set_seq(void) {
    for (int i = 0; i < 3 * MAXN + 8; i++) pad[i] = 0;
    for (int i = 0; i < N; i++) PB[i] = a[i];
    for (int k = 1; k < N; k++) {
        int c = 0;
        for (int i = 0; i + k < N; i++) c += a[i] * a[i + k];
        C[k] = c;
    }
    E = 0;
    for (int k = 1; k < N; k++) E += (long long)C[k] * C[k];
}

static void save_best(void) {
    FILE *f = fopen(outpath, "w");
    if (!f) return;
    for (int i = 0; i < N; i++) fputc(bestA[i] > 0 ? '+' : '-', f);
    fputc('\n', f);
    fclose(f);
}

static void record_best(void) {
    if (E < bestE) {
        bestE = E;
        memcpy(bestA, a, sizeof(int) * N);
        save_best();
        fprintf(stderr, "E=%lld score=%lld\n", bestE, 15842000000LL / bestE);
    }
}

static inline void compute_deltas(int *__restrict delta) {
    for (int i = 0; i < N; i++) delta[i] = 0;
    for (int k = 1; k < N; k++) {
        const int c4 = -4 * C[k];
        const int *__restrict pl = PB - k;
        const int *__restrict pr = PB + k;
        int *__restrict dl = delta;
        const int *__restrict ap = a;
        for (int i = 0; i < N; i++) {
            int s = pl[i] + pr[i];
            dl[i] += c4 * ap[i] * s + 4 * s * s;
        }
    }
}

static inline int delta_flip(int i) {
    int ai = a[i];
    int d = 0;
    for (int k = 1; k < N; k++) {
        int s = PB[i - k] + PB[i + k];
        int nc = C[k] - 2 * ai * s;
        d += nc * nc - C[k] * C[k];
    }
    return d;
}

static inline void apply_flip(int i, int delta) {
    int ai = a[i];
    for (int k = 1; k < N; k++) {
        int s = PB[i - k] + PB[i + k];
        C[k] += -2 * ai * s;
    }
    a[i] = -ai;
    PB[i] = -ai;
    E += delta;
}

static int tabu[MAXN];

int main(int argc, char **argv) {
    double tlimit = 5.0;
    int tlo = 14, thi = 24, stag = 3000;
    int startbest = 0;
    rs = 88172645463325252ULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-t")) tlimit = atof(argv[++i]);
        else if (!strcmp(argv[i], "-s")) rs = strtoull(argv[++i], 0, 10) * 6364136223846793005ULL + 1442695040888963407ULL;
        else if (!strcmp(argv[i], "-o")) outpath = argv[++i];
        else if (!strcmp(argv[i], "-ten")) { tlo = atoi(argv[++i]); thi = atoi(argv[++i]); }
        else if (!strcmp(argv[i], "-stag")) stag = atoi(argv[++i]);
    }
    if (!rs) rs = 12345;
    int delta[MAXN];
    long long runs = 0, moves = 0;
    int ilsq = 0, restart = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-ils")) ilsq = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-rand")) restart = 1;
    }
    int fresh = 1;
    while (cpu_now() < tlimit) {
        if (fresh) {
            for (int i = 0; i < N; i++) a[i] = (rnd() & 1) ? 1 : -1;
            set_seq();
            record_best();
        } else {
            memcpy(a, bestA, sizeof(int) * N);
            set_seq();
            for (int q = 0; q < ilsq; q++) {
                int i = rndint(N);
                apply_flip(i, delta_flip(i));
            }
            record_best();
        }
        fresh = 0;
        for (int i = 0; i < N; i++) tabu[i] = 0;
        long long iter = 0, runBest = E;
        long long lastImp = 0;
        runs++;
        while (cpu_now() < tlimit) {
            iter++;
            compute_deltas(delta);
            int bi = -1, bd = 0;
            for (int i = 0; i < N; i++) {
                if (tabu[i] > iter && E + delta[i] >= bestE) continue;
                if (bi < 0 || delta[i] < bd) { bd = delta[i]; bi = i; }
            }
            if (bi < 0) {
                for (int i = 0; i < N; i++)
                    if (bi < 0 || delta[i] < bd) { bd = delta[i]; bi = i; }
            }
            apply_flip(bi, bd);
            tabu[bi] = (int)iter + tlo + rndint(thi - tlo + 1);
            if (E < bestE) { record_best(); lastImp = iter; runBest = E; }
            else if (iter - lastImp > stag) break;
            else if (E < runBest) runBest = E;
            moves++;
        }
    }
    (void)restart;
    fprintf(stderr, "final best E=%lld score=%lld runs=%lld moves=%lld\n", bestE,
            15842000000LL / bestE, runs, moves);
    printf("%lld\n", bestE);
    return 0;
}
