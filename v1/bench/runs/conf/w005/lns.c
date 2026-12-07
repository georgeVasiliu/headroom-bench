#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 504
#define DX 7
#define DY 8
#define DZ 9
static int nb[N][6];
static unsigned char dist[N][N];
static int occ[N], cnt[N];
static int path[N + 8], n;
static int seg[64], best[64], bestlen, maxlen, nodes, budget, tgt;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (unsigned)(rs >> 11); }
static inline double rndf(void) { return (rnd() & 0xFFFFFF) / (double)0x1000000; }
static inline int id(int x, int y, int z) { return (x * DY + y) * DZ + z; }
static inline void place(int v) { occ[v] = 1; for (int k = 0; k < 6; k++) cnt[nb[v][k]]++; }
static inline void unplace(int v) { occ[v] = 0; for (int k = 0; k < 6; k++) cnt[nb[v][k]]--; }
static int cd(int a, int b, int m) { int d = abs(a - b); return d < m - d ? d : m - d; }

static int dfs(int head, int depth) {
    if (++nodes > budget) return 1;
    int ord[6] = {0, 1, 2, 3, 4, 5};
    for (int i = 5; i > 0; i--) { int j = rnd() % (i + 1); int t = ord[i]; ord[i] = ord[j]; ord[j] = t; }
    for (int q = 0; q < 6; q++) {
        int w = nb[head][ord[q]];
        if (occ[w]) continue;
        if (tgt >= 0) {
            int d = dist[w][tgt];
            if (d == 1) {
                if (cnt[w] == 2) {
                    int len = depth + 1;
                    if (len > bestlen || (len == bestlen && (rnd() & 1))) {
                        memcpy(best, seg, depth * sizeof(int)); best[depth] = w; bestlen = len;
                    }
                    if (len >= maxlen) return 1;
                }
                continue;
            }
            if (cnt[w] != 1) continue;
            if (depth + d > maxlen) continue;
            place(w); seg[depth] = w;
            int r = dfs(w, depth + 1);
            unplace(w);
            if (r) return 1;
        } else {
            if (cnt[w] != 1) continue;
            int len = depth + 1;
            if (len > bestlen || (len == bestlen && (rnd() & 1))) {
                memcpy(best, seg, depth * sizeof(int)); best[depth] = w; bestlen = len;
            }
            if (len >= maxlen) return 1;
            place(w); seg[depth] = w;
            int r = dfs(w, depth + 1);
            unplace(w);
            if (r) return 1;
        }
    }
    return 0;
}

static void save(const char *fn) {
    FILE *f = fopen(fn, "w");
    for (int i = 0; i < n; i++) { int v = path[i]; fprintf(f, "%d %d %d\n", v / (DY * DZ), (v / DZ) % DY, v % DZ); }
    fclose(f);
}

int main(int argc, char **argv) {
    double secs = atof(argv[1]); rs ^= (unsigned long long)atoll(argv[2]) * 0x9E3779B97F4A7C15ULL;
    double T0 = atof(argv[3]), T1 = atof(argv[4]);
    const char *inf = argv[5], *outf = argv[6];
    int maxL = argc > 7 ? atoi(argv[7]) : 10; budget = argc > 8 ? atoi(argv[8]) : 300;
    for (int i = 0; i < 20; i++) rnd();
    for (int x = 0; x < DX; x++) for (int y = 0; y < DY; y++) for (int z = 0; z < DZ; z++) {
        int v = id(x, y, z);
        nb[v][0] = id((x + 1) % DX, y, z); nb[v][1] = id((x + DX - 1) % DX, y, z);
        nb[v][2] = id(x, (y + 1) % DY, z); nb[v][3] = id(x, (y + DY - 1) % DY, z);
        nb[v][4] = id(x, y, (z + 1) % DZ); nb[v][5] = id(x, y, (z + DZ - 1) % DZ);
        for (int a = 0; a < DX; a++) for (int b = 0; b < DY; b++) for (int c = 0; c < DZ; c++)
            dist[v][id(a, b, c)] = cd(x, a, DX) + cd(y, b, DY) + cd(z, c, DZ);
    }
    n = 0;
    FILE *f = fopen(inf, "r");
    if (f) { int x, y, z; while (fscanf(f, "%d %d %d", &x, &y, &z) == 3) path[n++] = id(x, y, z); fclose(f); }
    if (n == 0) path[n++] = rnd() % N;
    for (int i = 0; i < n; i++) place(path[i]);
    int bestn = n; int old[64];
    clock_t t0 = clock(); double T = T0; long long it = 0, acc = 0, bb = 0, shr = 0;
    for (;; it++) {
        if ((it & 1023) == 0) {
            double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
            if (el > secs) break;
            T = T0 + (T1 - T0) * el / secs;
        }
        if (n >= 6 && rnd() % 16 == 0) {
            if (rnd() & 1) { for (int a = 0, b = n - 1; a < b; a++, b--) { int t = path[a]; path[a] = path[b]; path[b] = t; } }
            int e = path[n - 1], s = rnd() % 6;
            for (int q = 0; q < 6; q++) {
                int w = nb[e][(q + s) % 6];
                if (occ[w] || cnt[w] != 2) continue;
                int u = -1;
                for (int k = 0; k < 6; k++) { int x = nb[w][k]; if (occ[x] && x != e) u = x; }
                int j = -1;
                for (int k = 0; k < n; k++) if (path[k] == u) { j = k; break; }
                if (j < 0 || j > n - 3) continue;
                unplace(path[j + 1]); place(w); path[j + 1] = w;
                for (int a = j + 2, b = n - 1; a < b; a++, b--) { int t = path[a]; path[a] = path[b]; path[b] = t; }
                bb++;
                break;
            }
            continue;
        }
        int endmove = (n < 4) || (rnd() % 8 == 0);
        int L, i;
        if (endmove) {
            if (rnd() & 1) { for (int a = 0, b = n - 1; a < b; a++, b--) { int t = path[a]; path[a] = path[b]; path[b] = t; } }
            L = rnd() % (maxL + 1); if (L > n - 1) L = n - 1;
            i = n - 1 - L; tgt = -1; maxlen = L + 3;
        } else {
            L = 1 + rnd() % maxL; if (L > n - 2) L = n - 2;
            i = rnd() % (n - L - 1); tgt = path[i + L + 1]; maxlen = L + 2;
            if (L >= 3 && rndf() < T) { maxlen = L - 2; shr++; }
        }
        for (int k = 0; k < L; k++) { old[k] = path[i + 1 + k]; unplace(old[k]); }
        bestlen = -1; nodes = 0;
        dfs(path[i], 0);
        int ok = 0;
        if (bestlen >= 0 || (endmove && bestlen < 0)) {
            int bl = bestlen < 0 ? 0 : bestlen;
            int delta = bl - L;
            if (!(endmove == 0 && bestlen < 0))
                ok = 1;
            if (ok) {
                if (!endmove) memmove(path + i + 1 + bl, path + i + 1 + L, (n - (i + 1 + L)) * sizeof(int));
                for (int k = 0; k < bl; k++) { path[i + 1 + k] = best[k]; place(best[k]); }
                n += delta; acc++;
                if (n > bestn) { bestn = n; save(outf); }
            }
        }
        if (!ok) for (int k = 0; k < L; k++) place(old[k]);
    }
    printf("iters %lld acc %lld bb %lld shr %lld final %d best %d\n", it, acc, bb, shr, n, bestn);
    return 0;
}
