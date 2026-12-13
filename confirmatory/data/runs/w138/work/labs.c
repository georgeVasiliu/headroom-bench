#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 512
static int n = 178;
static signed char a[MAXN];
static int C[MAXN];
static int best_E = 1 << 30;
static signed char best_a[MAXN];
static unsigned long long rs = 88172645463325252ULL;

static inline unsigned long long xr(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline int rnd(int m) { return (int)(xr() % (unsigned)m); }

static void computeC(void) {
    for (int k = 1; k < n; k++) { int c = 0; for (int i = 0; i + k < n; i++) c += a[i] * a[i + k]; C[k] = c; }
}
static int energy(void) { int E = 0; for (int k = 1; k < n; k++) E += C[k] * C[k]; return E; }

static void flip(int j) {
    int aj = a[j];
    for (int k = 1; k < n; k++) {
        int s = 0;
        if (j + k < n) s += a[j + k];
        if (j - k >= 0) s += a[j - k];
        C[k] -= 2 * aj * s;
    }
    a[j] = (signed char)(-aj);
}

/* delta for flipping i, given current C and a */
static int delta(int i) {
    int ai = a[i], d = 0;
    for (int k = 1; k < n; k++) {
        int s = 0;
        if (i + k < n) s += a[i + k];
        if (i - k >= 0) s += a[i - k];
        d += -4 * ai * s * C[k] + 4 * s * s;
    }
    return d;
}

static void savebest(const char *path) {
    FILE *f = fopen(path, "w");
    for (int i = 0; i < n; i++) fputc(best_a[i] > 0 ? '+' : '-', f);
    fputc('\n', f);
    fclose(f);
}

int main(int argc, char **argv) {
    /* args: iters tenure_lo tenure_hi seed outfile */
    long long iters = atoll(argv[1]);
    int tlo = atoi(argv[2]), thi = atoi(argv[3]);
    rs ^= (unsigned long long)atoll(argv[4]) * 2654435761ULL + 12345;
    const char *out = argv[5];
    long long total = 0;
    double t0 = (double)clock() / CLOCKS_PER_SEC;
    int restarts = 0;
    while (total < iters) {
        /* random init */
        for (int i = 0; i < n; i++) a[i] = (xr() & 1) ? 1 : -1;
        computeC();
        int E = energy();
        restarts++;
        int tabu[MAXN];
        memset(tabu, 0, sizeof(int) * n);
        long long it = 0;
        long long stall = 0;
        while (it < iters && total < iters) {
            it++; total++;
            int bi = -1, bd = 1 << 30;
            for (int i = 0; i < n; i++) {
                int d = delta(i);
                if (tabu[i] > it && !(E + d < best_E)) continue;
                if (d < bd) { bd = d; bi = i; }
            }
            if (bi < 0) { memset(tabu, 0, sizeof(int) * n); continue; }
            flip(bi);
            E += bd;
            tabu[bi] = (int)(it + tlo + rnd(thi - tlo + 1));
            if (E < best_E) {
                best_E = E; memcpy(best_a, a, n); savebest(out); stall = 0;
            } else stall++;
            if (stall > 20000) break;
        }
    }
    double t1 = (double)clock() / CLOCKS_PER_SEC;
    fprintf(stderr, "best_E=%d iters=%lld restarts=%d time=%.2f\n", best_E, total, restarts, t1 - t0);
    savebest(out);
    return 0;
}
