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
static long long bestE;

static double cpu_now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static void set_seq(const int *s) {
    for (int i = 0; i < N; i++) a[i] = s[i];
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

static void save_best(const char *path) {
    FILE *f = fopen(path, "w");
    if (!f) return;
    for (int i = 0; i < N; i++) fputc(bestA[i] > 0 ? '+' : '-', f);
    fputc('\n', f);
    fclose(f);
}

static void record_best(const char *path) {
    if (E < bestE) {
        bestE = E;
        memcpy(bestA, a, sizeof(int) * N);
        save_best(path);
        fprintf(stderr, "new best E=%lld  score=%lld\n", bestE, 15842000000LL / bestE);
    }
}

/* delta[i] = change in E if a[i] is flipped */
static void compute_deltas(int *delta) {
    for (int i = 0; i < N; i++) delta[i] = 0;
    for (int k = 1; k < N; k++) {
        int c = C[k];
        int c4 = -4 * c;
        const int *pl = PB - k;
        const int *pr = PB + k;
        for (int i = 0; i < N; i++) {
            int s = pl[i] + pr[i];
            delta[i] += c4 * a[i] * s + 4 * s * s;
        }
    }
}

static void apply_flip(int i, int delta) {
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

static void run_tabu(const char *path, double tlimit, int tenure_lo, int tenure_hi,
                     int stag_limit, int perturb_q) {
    int delta[MAXN];
    while (cpu_now() < tlimit) {
        /* random start */
        for (int i = 0; i < N; i++) a[i] = (rnd() & 1) ? 1 : -1;
        set_seq(a);
        record_best(path);
        for (int i = 0; i < N; i++) tabu[i] = 0;
        long long localBest = E;
        int stag = 0;
        long long iter = 0;
        while (cpu_now() < tlimit) {
            iter++;
            compute_deltas(delta);
            int bi = -1;
            long long bd = 0;
            for (int i = 0; i < N; i++) {
                int allow = (tabu[i] <= iter) || (E + delta[i] < bestE) ||
                            (E + delta[i] < localBest);
                if (!allow) continue;
                if (bi < 0 || delta[i] < bd) { bd = delta[i]; bi = i; }
            }
            if (bi < 0) { /* everything tabu: pick best ignoring tabu */
                for (int i = 0; i < N; i++)
                    if (bi < 0 || delta[i] < bd) { bd = delta[i]; bi = i; }
            }
            apply_flip(bi, (int)bd);
            tabu[bi] = (int)iter + tenure_lo + rndint(tenure_hi - tenure_lo + 1);
            if (E < localBest) {
                localBest = E;
                stag = 0;
                record_best(path);
            } else if (++stag > stag_limit) {
                /* perturb: random flips from current */
                for (int q = 0; q < perturb_q; q++) {
                    int i = rndint(N);
                    int d = 0;
                    {
                        int ai = a[i];
                        for (int k = 1; k < N; k++) {
                            int s = PB[i - k] + PB[i + k];
                            int nc = C[k] - 2 * ai * s;
                            d += nc * nc - C[k] * C[k];
                        }
                    }
                    apply_flip(i, d);
                }
                for (int i = 0; i < N; i++) tabu[i] = 0;
                localBest = E;
                stag = 0;
                record_best(path);
            }
        }
    }
}

/* simulated annealing with random flips */
static void run_sa(const char *path, double tlimit, double t0, double t1) {
    while (cpu_now() < tlimit) {
        for (int i = 0; i < N; i++) a[i] = (rnd() & 1) ? 1 : -1;
        set_seq(a);
        record_best(path);
        double T = t0;
        long long steps = 0;
        double ratio = pow(t1 / t0, 1.0 / 2000000.0);
        while (cpu_now() < tlimit) {
            steps++;
            if ((steps & 0xFFFF) == 0) T *= ratio;
            if (T < t1) { T = t0; /* reheat: restart-ish */ }
            int i = rndint(N);
            int ai = a[i];
            int d = 0;
            for (int k = 1; k < N; k++) {
                int s = PB[i - k] + PB[i + k];
                int nc = C[k] - 2 * ai * s;
                d += nc * nc - C[k] * C[k];
            }
            if (d <= 0 || (double)rnd() / 18446744073709551616.0 < exp(-(double)d / T)) {
                apply_flip(i, d);
                record_best(path);
            }
        }
    }
}

int main(int argc, char **argv) {
    const char *path = "best.txt";
    double tlimit = 5.0;
    int mode = 0;
    int tenure_lo = 8, tenure_hi = 14, stag_limit = 5000, perturb_q = 6;
    rs = 88172645463325252ULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-t")) tlimit = atof(argv[++i]);
        else if (!strcmp(argv[i], "-s")) rs = strtoull(argv[++i], 0, 10) * 2654435761ULL + 1;
        else if (!strcmp(argv[i], "-o")) path = argv[++i];
        else if (!strcmp(argv[i], "-m")) mode = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-ten")) { tenure_lo = atoi(argv[++i]); tenure_hi = atoi(argv[++i]); }
        else if (!strcmp(argv[i], "-stag")) stag_limit = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-pq")) perturb_q = atoi(argv[++i]);
    }
    if (rs == 0) rs = 12345;
    bestE = (long long)1 << 60;
    if (mode == 0) run_tabu(path, tlimit, tenure_lo, tenure_hi, stag_limit, perturb_q);
    else run_sa(path, tlimit, 8.0, 0.6);
    fprintf(stderr, "final best E=%lld score=%lld\n", bestE, 15842000000LL / bestE);
    printf("%lld\n", bestE);
    return 0;
}
