#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 256
static int N = 178;
static int a[MAXN], C[MAXN], pad[3 * MAXN + 8];
#define PB (pad + MAXN + 2)
static long long E;
static int bestA[MAXN];
static long long bestE;
static const char *outpath = "q2.txt";

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline int rndint(int n) { return (int)(rnd() % (unsigned)n); }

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

/* pair delta for flipping i and j (i<j) */
static inline long long pair_delta(int i, int j) {
    long long d = 0;
    int ai = a[i], aj = a[j];
    int kij = j - i;
    for (int k = 1; k < N; k++) {
        int s1 = PB[i - k] + PB[i + k];
        int s2 = PB[j - k] + PB[j + k];
        int D = -2 * ai * s1 - 2 * aj * s2;
        if (k == kij) D += 2 * ai * aj;
        d += 2LL * C[k] * D + (long long)D * D;
    }
    return d;
}

static inline long long single_delta(int i) {
    long long d = 0;
    int ai = a[i];
    for (int k = 1; k < N; k++) {
        int s = PB[i - k] + PB[i + k];
        int D = -2 * ai * s;
        d += 2LL * C[k] * D + (long long)D * D;
    }
    return d;
}

int main(int argc, char **argv) {
    double tlimit = 5.0;
    const char *inpath = "solution.txt";
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-t")) tlimit = atof(argv[++i]);
        else if (!strcmp(argv[i], "-s")) rs = strtoull(argv[++i], 0, 10) * 6364136223846793005ULL + 1442695040888963407ULL;
        else if (!strcmp(argv[i], "-i")) inpath = argv[++i];
        else if (!strcmp(argv[i], "-o")) outpath = argv[++i];
    }
    if (!rs) rs = 12345;
    FILE *f = fopen(inpath, "r");
    if (!f) { fprintf(stderr, "no input\n"); return 1; }
    char buf[100000];
    size_t n = fread(buf, 1, sizeof(buf) - 1, f);
    fclose(f);
    buf[n] = 0;
    int cnt = 0;
    for (size_t i = 0; i < n; i++) {
        if (buf[i] == '+') a[cnt++] = 1;
        else if (buf[i] == '-') a[cnt++] = -1;
        if (cnt == N) break;
    }
    if (cnt != N) { fprintf(stderr, "bad input\n"); return 1; }
    set_seq();
    bestE = E;
    memcpy(bestA, a, sizeof(int) * N);
    fprintf(stderr, "start E=%lld\n", E);
    int first = 1;
    long long iters = 0;
    while (cpu_now() < tlimit) {
        if (!first) {
            int q = 2 + rndint(3);
            for (int t = 0; t < q; t++) a[rndint(N)] *= -1;
            set_seq();
        }
        first = 0;
        /* descent */
        for (;;) {
            if (cpu_now() >= tlimit) break;
            long long bd = 0;
            int bi = -1, bj = -1;
            for (int i = 0; i < N; i++) {
                long long d = single_delta(i);
                if (d < bd) { bd = d; bi = i; bj = -1; }
                else if (d == bd && bi >= 0 && (rnd() & 1)) { bi = i; bj = -1; }
            }
            for (int i = 0; i < N; i++) {
                for (int j = i + 1; j < N; j++) {
                    long long d = pair_delta(i, j);
                    if (d < bd) { bd = d; bi = i; bj = j; }
                    else if (d == bd && bi >= 0 && (rnd() & 1)) { bi = i; bj = j; }
                }
            }
            if (bi < 0) break;
            a[bi] *= -1;
            if (bj >= 0) a[bj] *= -1;
            set_seq();
            iters++;
        }
        record_best();
    }
    record_best();
    fprintf(stderr, "final best E=%lld score=%lld iters=%lld\n", bestE, 15842000000LL / bestE, iters);
    return 0;
}
