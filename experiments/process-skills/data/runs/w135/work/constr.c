/* Constructions: rotated Legendre sequences (primes >= n, truncated) and beam search. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXN 512
#define W 600
static int n = 178;

static int energy(int *s, int m) {
    int E = 0;
    for (int k = 1; k < m; k++) { int c = 0; for (int i = 0; i + k < m; i++) c += s[i] * s[i + k]; E += c * c; }
    return E;
}
static int legendre_ok(int p) { if (p < 2) return 0; for (int d = 2; d * d <= p; d++) if (p % d == 0) return 0; return 1; }
static void save(const char *fn, int *s, int m) {
    FILE *f = fopen(fn, "w");
    for (int i = 0; i < m; i++) fputc(s[i] > 0 ? '+' : '-', f);
    fputc('\n', f); fclose(f);
}

static int a[MAXN];
static int bs[MAXN], bsC[MAXN], bsE;

int main(void) {
    int bestE = 1 << 30, bests[MAXN];
    int primes[] = {179, 181, 191, 193, 197, 199, 211};
    for (int pi = 0; pi < 7; pi++) {
        int p = primes[pi];
        if (!legendre_ok(p)) continue;
        int L[MAXN];
        for (int i = 0; i < p; i++) {
            int ls = 1;
            if (i != 0) {
                long long r = 1, b = i, e = (p - 1) / 2;
                while (e) { if (e & 1) r = r * b % p; b = b * b % p; e >>= 1; }
                ls = (r == 1) ? 1 : -1;
            }
            L[i] = ls;
        }
        int ploc = 1 << 30;
        for (int r = 0; r < p; r++) {
            for (int i = 0; i < n; i++) a[i] = L[(r + i) % p];
            int E = energy(a, n);
            if (E < ploc) ploc = E;
            if (E < bestE) { bestE = E; memcpy(bests, a, sizeof(int) * n); }
        }
        printf("legendre p=%d best rot E=%d F=%.3f\n", p, ploc, (double)n * n / (2.0 * ploc));
    }
    save("/work/leg.txt", bests, n);
    printf("legendre overall best E=%d F=%.3f score=%lld\n", bestE, (double)n * n / (2.0 * bestE), 15842000000LL / bestE);

    /* beam search: entries (prefix, C array, partial energy) */
    static int bp[W][MAXN], bc[W][MAXN], be[W];
    int nb = 1;
    bp[0][0] = 1; be[0] = 0;
    for (int len = 2; len <= n; len++) {
        static int cp[2 * W][MAXN], cc[2 * W][MAXN], ce[2 * W];
        int nc = 0;
        for (int b = 0; b < nb; b++) {
            for (int sg = 0; sg < 2; sg++) {
                memcpy(cp[nc], bp[b], sizeof(int) * (len - 1));
                memcpy(cc[nc], bc[b], sizeof(int) * len);
                int bit = sg ? 1 : -1;
                cp[nc][len - 1] = bit;
                int E = 0;
                for (int k = 1; k < len; k++) {
                    int v = cc[nc][k] + bit * cp[nc][len - 1 - k];
                    cc[nc][k] = v;
                    E += v * v;
                }
                ce[nc] = E;
                nc++;
            }
        }
        int keep = nc < W ? nc : W;
        for (int i = 0; i < keep; i++) {
            int bi = -1, bv = 1 << 30;
            for (int j = 0; j < nc; j++) if (ce[j] < bv) { bv = ce[j]; bi = j; }
            memcpy(bp[i], cp[bi], sizeof(int) * len);
            memcpy(bc[i], cc[bi], sizeof(int) * len);
            be[i] = ce[bi];
            ce[bi] = 1 << 30;
        }
        nb = keep;
    }
    memcpy(bests, bp[0], sizeof(int) * n);
    bsE = be[0];
    save("/work/beam.txt", bests, n);
    printf("beam best E=%d F=%.3f score=%lld\n", bsE, (double)n * n / (2.0 * bsE), 15842000000LL / bsE);
    return 0;
}
