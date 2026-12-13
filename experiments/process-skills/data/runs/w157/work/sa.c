#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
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
static inline double rndd(void) { return (double)(rnd() >> 11) * (1.0 / 9007199254740992.0); }
static inline int rndint(int n) { return (int)(rnd() % (unsigned)n); }

static long long E;
static int bestA[MAXN];
static long long bestE = (long long)1 << 60;
static const char *outpath = "best.txt";
static int verbose = 0;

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
        if (verbose) fprintf(stderr, "E=%lld score=%lld\n", bestE, 15842000000LL / bestE);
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

/* ---- general SA ---- */
static void sa_general(double tlimit, double t0, double t1, long long cyc) {
    double decay = pow(t1 / t0, 1.0 / (double)cyc);
    while (cpu_now() < tlimit) {
        for (int i = 0; i < N; i++) a[i] = (rnd() & 1) ? 1 : -1;
        set_seq();
        record_best();
        double T = t0;
        for (long long st = 0; st < cyc; st++) {
            int i = rndint(N);
            int d = delta_flip(i);
            if (d <= 0 || rndd() < exp(-(double)d / T)) {
                apply_flip(i, d);
                if (E < bestE) record_best();
            }
            T *= decay;
        }
        if (cpu_now() >= tlimit) break;
    }
}

/* ---- skew-symmetric SA ---- */
/* A[N-1-i] = (-1)^(i+1) A[i]  (0-based) */
static void init_skew(void) {
    for (int i = 0; i < N; i++) a[i] = 0;
    for (int i = 0; i <= N / 2 - 1; i++) {
        int v = (rnd() & 1) ? 1 : -1;
        a[i] = v;
        a[N - 1 - i] = (((i + 1) & 1) ? -1 : 1) * v;
    }
}

static inline int pair_flip(int i) {
    int j = N - 1 - i;
    int d = delta_flip(i);
    apply_flip(i, d);
    int d2 = delta_flip(j);
    apply_flip(j, d2);
    return d + d2;
}

static void sa_skew(double tlimit, double t0, double t1, long long cyc) {
    double decay = pow(t1 / t0, 1.0 / (double)cyc);
    while (cpu_now() < tlimit) {
        init_skew();
        set_seq();
        record_best();
        double T = t0;
        for (long long st = 0; st < cyc; st++) {
            int i = rndint(N / 2);
            int d = pair_flip(i);
            if (!(d <= 0 || rndd() < exp(-(double)d / T))) {
                pair_flip(i); /* revert */
            } else if (E < bestE) record_best();
            T *= decay;
        }
        if (cpu_now() >= tlimit) break;
    }
}

int main(int argc, char **argv) {
    double tlimit = 5.0, t0 = 3.0, t1 = 0.35;
    long long cyc = 200000;
    int mode = 0;
    rs = 88172645463325252ULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-t")) tlimit = atof(argv[++i]);
        else if (!strcmp(argv[i], "-s")) rs = strtoull(argv[++i], 0, 10) * 6364136223846793005ULL + 1442695040888963407ULL;
        else if (!strcmp(argv[i], "-o")) outpath = argv[++i];
        else if (!strcmp(argv[i], "-m")) mode = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-t0")) t0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "-t1")) t1 = atof(argv[++i]);
        else if (!strcmp(argv[i], "-L")) cyc = atoll(argv[++i]);
        else if (!strcmp(argv[i], "-v")) verbose = 1;
    }
    if (!rs) rs = 12345;
    if (mode == 0) sa_general(tlimit, t0, t1, cyc);
    else sa_skew(tlimit, t0, t1, cyc);
    fprintf(stderr, "final best E=%lld score=%lld\n", bestE, 15842000000LL / bestE);
    printf("%lld\n", bestE);
    return 0;
}
