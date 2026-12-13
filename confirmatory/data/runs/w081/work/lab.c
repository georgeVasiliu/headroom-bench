#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define MAXN 200
static int n = 178;
static int8_t mem[3 * MAXN];
static int8_t *b = mem + MAXN;      /* b[i] for i in [-MAXN, 2*MAXN], zero outside 1..n */
static int16_t C[MAXN];             /* C[1..n-1] */
static int tabu[MAXN];
static int8_t cur[MAXN + 1];
static int8_t besta[MAXN + 1];
static long long bestE = 1LL << 60;

static uint64_t rs;
static inline uint64_t rnd64(void) {
    uint64_t z = (rs += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static void set_seq(const int8_t *a) {
    for (int i = 1; i <= n; i++) b[i] = a[i];
    for (int i = 1; i <= n; i++) cur[i] = a[i];
}

static long long compute_C(void) {
    long long E = 0;
    for (int k = 1; k < n; k++) {
        int c = 0;
        for (int i = 1; i + k <= n; i++) c += b[i] * b[i + k];
        C[k] = (int16_t)c;
        E += (long long)c * c;
    }
    return E;
}

static char PREFIX[64]="";
static void save_solution(const int8_t *a, long long E) {
    char p[128],q[128];
    snprintf(p,sizeof p,"/work/%ssol_tmp.txt",PREFIX); snprintf(q,sizeof q,"/work/%ssolution.txt",PREFIX);
    FILE *f = fopen(p, "w");
    if (!f) return;
    for (int i = 1; i <= n; i++) fputc(a[i] > 0 ? '+' : '-', f);
    fputc('\n', f);
    fclose(f);
    rename(p, q);
    fprintf(stderr, "  [saved E=%lld score=%lld]\n", E, 15842000000LL / E);
}

static int load_incumbent(int8_t *a) {
    char pi[128]; snprintf(pi,sizeof pi,"/work/%sincumbent.txt",PREFIX);
    FILE *f = fopen(pi, "r");
    if (!f) return 0;
    int i = 0, c;
    while ((c = fgetc(f)) != EOF && i < n) {
        if (c == '+') a[++i] = 1;
        else if (c == '-') a[++i] = -1;
    }
    fclose(f);
    return i == n;
}

static void write_incumbent(const int8_t *a) {
    char p[128],q[128];
    snprintf(p,sizeof p,"/work/%sinc_tmp.txt",PREFIX); snprintf(q,sizeof q,"/work/%sincumbent.txt",PREFIX);
    FILE *f = fopen(p, "w");
    if (!f) return;
    for (int i = 1; i <= n; i++) fputc(a[i] > 0 ? '+' : '-', f);
    fputc('\n', f);
    fclose(f);
    rename(p, q);
}

/* tabu search run; returns best energy found in this run */
static long long tabu_run(int8_t *a, long long timelimit_ms_used, int tmin, int tmax,
                          long long stall, long long *steps_out) {
    set_seq(a);
    long long E = compute_C();
    long long localbest = E;
    int8_t lbesta[MAXN + 1];
    memcpy(lbesta, a, sizeof(int8_t) * (n + 1));
    for (int i = 0; i <= n; i++) tabu[i] = 0;
    long long iter = 0, lastimp = 0;
    long long steps = 0;
    while (1) {
        int bd = 1 << 30, bi = -1;
        for (int i = 1; i <= n; i++) {
            int ai = b[i];
            int s = 0;
            for (int k = 1; k < n; k++) {
                int d = b[i + k] + b[i - k];
                s += d * d - ai * d * C[k];
            }
            s *= 4;
            if (tabu[i] > iter && E + s >= localbest) continue;
            if (s < bd || (s == bd && (rnd64() & 1))) { bd = s; bi = i; }
        }
        if (bi < 0) { /* all tabu: force random */
            bi = 1 + (int)(rnd64() % n);
            bd = 0;
            int ai = b[bi]; int s = 0;
            for (int k = 1; k < n; k++) { int d = b[bi + k] + b[bi - k]; s += d * d - ai * d * C[k]; }
            bd = 4 * s;
        }
        int ai = b[bi];
        b[bi] = (int8_t)(-ai);
        for (int k = 1; k < n; k++) C[k] = (int16_t)(C[k] - 2 * ai * (b[bi + k] + b[bi - k]));
        E += bd;
        iter++;
        steps++;
        tabu[bi] = (int)(iter + tmin + (int)(rnd64() % (uint64_t)(tmax - tmin + 1)));
        if (E < localbest) {
            localbest = E; lastimp = iter;
            for (int i = 1; i <= n; i++) lbesta[i] = b[i];
        }
        if (iter - lastimp > stall) break;
    }
    memcpy(a, lbesta, sizeof(int8_t) * (n + 1));
    *steps_out = steps;
    return localbest;
}

int main(int argc, char **argv) {
    double tlimit = argc > 1 ? atof(argv[1]) : 10.0;
    rs = argc > 2 ? strtoull(argv[2], 0, 10) : 12345;
    int tmin = argc > 3 ? atoi(argv[3]) : 10;
    int tmax = argc > 4 ? atoi(argv[4]) : 30;
    long long stall = argc > 5 ? atoll(argv[5]) : 20000;
    int perturb = argc > 6 ? atoi(argv[6]) : 0;
    double tfrac = argc > 7 ? atof(argv[7]) : 0.0; /* fraction of run started from incumbent */

    if (argc > 8) snprintf(PREFIX, sizeof PREFIX, "%s", argv[8]);
    memset(mem, 0, sizeof(mem));
    n = 178;
    int8_t a[MAXN + 1];
    int8_t inc[MAXN + 1];
    int have_inc = load_incumbent(inc);

    clock_t t0 = clock();
    long long totsteps = 0, runs = 0;
    while ((double)(clock() - t0) / CLOCKS_PER_SEC < tlimit) {
        double used = (double)(clock() - t0) / CLOCKS_PER_SEC;
        int use_inc = have_inc && (perturb > 0) && ((double)used / tlimit >= tfrac);
        if (use_inc) {
            for (int i = 1; i <= n; i++) a[i] = inc[i];
            int nf = 1 + (int)(rnd64() % (uint64_t)perturb);
            for (int t = 0; t < nf; t++) { int p = 1 + (int)(rnd64() % n); a[p] = (int8_t)-a[p]; }
        } else {
            for (int i = 1; i <= n; i++) a[i] = (rnd64() & 1) ? 1 : -1;
        }
        long long st;
        long long e = tabu_run(a, 0, tmin, tmax, stall, &st);
        totsteps += st;
        runs++;
        if (e < bestE) {
            bestE = e;
            memcpy(besta, a, sizeof(int8_t) * (n + 1));
            save_solution(besta, bestE);
            write_incumbent(besta);
            if (have_inc) { /* also merge: incumbent improved */
                memcpy(inc, besta, sizeof(int8_t) * (n + 1));
            }
        }
        fprintf(stderr, "run %lld: E=%lld steps=%lld bestE=%lld t=%.1f\n", runs, e, st, bestE,
                (double)(clock() - t0) / CLOCKS_PER_SEC);
    }
    fprintf(stderr, "DONE bestE=%lld score=%lld totsteps=%lld runs=%lld\n", bestE,
            15842000000LL / bestE, totsteps, runs);
    return 0;
}
