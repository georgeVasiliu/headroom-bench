#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 504
static int nbr[N][6];
static int D[3] = {7, 8, 9};

static int idx3(int x, int y, int z) { return (x * 8 + y) * 9 + z; }
static void coords(int i, int *x, int *y, int *z) {
    *z = i % 9; i /= 9; *y = i % 8; *x = i / 8;
}

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void) {
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs;
}
static inline double rnd01(void) { return (rnd() >> 11) * (1.0 / 9007199254740992.0); }

/* state */
static int cnt[N], nxt[N], prv[N], inpath[N];
static int head, tail, plen;

static inline void push_front(int v) {
    inpath[v] = 1; prv[v] = -1; nxt[v] = head;
    if (head >= 0) prv[head] = v; else tail = v;
    head = v; plen++;
    for (int k = 0; k < 6; k++) cnt[nbr[v][k]]++;
}
static inline void push_back(int v) {
    inpath[v] = 1; nxt[v] = -1; prv[v] = tail;
    if (tail >= 0) nxt[tail] = v; else head = v;
    tail = v; plen++;
    for (int k = 0; k < 6; k++) cnt[nbr[v][k]]++;
}
static inline void pop_front(void) {
    int v = head; head = nxt[v];
    if (head >= 0) prv[head] = -1; else tail = -1;
    inpath[v] = 0; nxt[v] = -1; prv[v] = -1; plen--;
    for (int k = 0; k < 6; k++) cnt[nbr[v][k]]--;
}
static inline void pop_back(void) {
    int v = tail; tail = prv[v];
    if (tail >= 0) nxt[tail] = -1; else head = -1;
    inpath[v] = 0; nxt[v] = -1; prv[v] = -1; plen--;
    for (int k = 0; k < 6; k++) cnt[nbr[v][k]]--;
}
static inline void insert_between(int u, int v, int w) {
    nxt[u] = w; prv[w] = u; nxt[w] = v; prv[v] = w; inpath[w] = 1; plen++;
    for (int k = 0; k < 6; k++) cnt[nbr[w][k]]++;
}

/* snapshot */
typedef struct { int cnt[N], nxt[N], prv[N], inpath[N]; int head, tail, plen; } Snap;
static Snap snapbuf;
static inline void snap(void) {
    memcpy(snapbuf.cnt, cnt, sizeof cnt); memcpy(snapbuf.nxt, nxt, sizeof nxt);
    memcpy(snapbuf.prv, prv, sizeof prv); memcpy(snapbuf.inpath, inpath, sizeof inpath);
    snapbuf.head = head; snapbuf.tail = tail; snapbuf.plen = plen;
}
static inline void restore(void) {
    memcpy(cnt, snapbuf.cnt, sizeof cnt); memcpy(nxt, snapbuf.nxt, sizeof nxt);
    memcpy(prv, snapbuf.prv, sizeof prv); memcpy(inpath, snapbuf.inpath, sizeof inpath);
    head = snapbuf.head; tail = snapbuf.tail; plen = snapbuf.plen;
}

static double NOISE = 1.0;

static void extend(void) {
    for (;;) {
        int best = -1, bestfront = 0; double bestkey = 1e18;
        for (int f = 0; f < 2; f++) {
            int e = f ? head : tail;
            for (int k = 0; k < 6; k++) {
                int w = nbr[e][k];
                if (!inpath[w] && cnt[w] == 1) {
                    int o = 0;
                    for (int j = 0; j < 6; j++) {
                        int u = nbr[w][j];
                        if (u != e && !inpath[u] && cnt[u] == 0) o++;
                    }
                    double key = o + NOISE * rnd01();
                    if (key < bestkey) { bestkey = key; best = w; bestfront = f; }
                }
            }
        }
        if (best >= 0) {
            if (bestfront) push_front(best); else push_back(best);
            continue;
        }
        int done = 0;
        for (int w = 0; w < N; w++) {
            if (inpath[w] || cnt[w] != 2) continue;
            int a = -1, b = -1;
            for (int j = 0; j < 6; j++) {
                int u = nbr[w][j];
                if (inpath[u]) { if (a < 0) a = u; else b = u; }
            }
            if (a >= 0 && b >= 0) {
                if (nxt[a] == b) { insert_between(a, b, w); done = 1; break; }
                if (nxt[b] == a) { insert_between(b, a, w); done = 1; break; }
            }
        }
        if (!done) return;
    }
}

static int bestpath[N], bestlen = 0;

static void save(const char *fn) {
    int v = head, i = 0;
    while (v >= 0) { bestpath[i++] = v; v = nxt[v]; }
    FILE *f = fopen(fn, "w");
    for (int j = 0; j < i; j++) {
        int x, y, z; coords(bestpath[j], &x, &y, &z);
        fprintf(f, "%d %d %d\n", x, y, z);
    }
    fclose(f);
    bestlen = i;
}

static int load(const char *fn) {
    FILE *f = fopen(fn, "r");
    if (!f) return 0;
    int x, y, z;
    head = tail = -1; plen = 0;
    while (fscanf(f, "%d %d %d", &x, &y, &z) == 3) push_back(idx3(x, y, z));
    fclose(f);
    return plen;
}

int main(int argc, char **argv) {
    /* build graph */
    for (int x = 0; x < 7; x++)
        for (int y = 0; y < 8; y++)
            for (int z = 0; z < 9; z++) {
                int i = idx3(x, y, z), t = 0;
                nbr[i][t++] = idx3((x + 1) % 7, y, z);
                nbr[i][t++] = idx3((x + 6) % 7, y, z);
                nbr[i][t++] = idx3(x, (y + 1) % 8, z);
                nbr[i][t++] = idx3(x, (y + 7) % 8, z);
                nbr[i][t++] = idx3(x, y, (z + 1) % 9);
                nbr[i][t++] = idx3(x, y, (z + 8) % 9);
            }
    long seed = (argc > 1) ? atol(argv[1]) : 1;
    double tlimit = (argc > 2) ? atof(argv[2]) : 30.0;
    const char *out = (argc > 3) ? argv[3] : "/work/bestC.txt";
    const char *initf = (argc > 4) ? argv[4] : NULL;
    rs = 88172645463325252ULL ^ (unsigned long long)(seed * 2654435761ULL + 12345);
    for (int i = 0; i < 20; i++) rnd();

    clock_t t0 = clock();
    head = tail = -1; plen = 0;
    for (int i = 0; i < N; i++) { cnt[i] = 0; nxt[i] = prv[i] = -1; inpath[i] = 0; }
    if (initf && load(initf)) {
        /* loaded */
    } else {
        push_back((int)(rnd() % N));
        NOISE = 1.0;
        extend();
    }
    save(out);
    fprintf(stderr, "init %d\n", bestlen);

    double T = 2.0;
    long it = 0;
    while ((double)(clock() - t0) / CLOCKS_PER_SEC < tlimit) {
        it++;
        snap();
        int curlen = plen;
        /* perturbation */
        double u = rnd01();
        int k;
        if (u < 0.5) k = 1 + (int)(-log(rnd01()) * 2.0);
        else if (u < 0.85) k = 1 + (int)(rnd01() * 15);
        else k = 1 + (int)(rnd01() * (curlen / 2));
        if (k > curlen - 1) k = curlen - 1;
        if (k < 1) k = 1;
        int endsel = (int)(rnd() % 2);
        if (u > 0.9) {
            int k1 = k / 2, k2 = k - k1;
            for (int i = 0; i < k1 && plen > 1; i++) pop_front();
            for (int i = 0; i < k2 && plen > 1; i++) pop_back();
        } else {
            for (int i = 0; i < k && plen > 1; i++) { if (endsel) pop_front(); else pop_back(); }
        }
        double v = rnd01();
        NOISE = (v < 0.4) ? 0.0 : (v < 0.75) ? 0.5 : (v < 0.93) ? 1.5 : 3.0;
        extend();
        if (plen > bestlen) { save(out); fprintf(stderr, "it %ld len %d t=%.1f\n", it, bestlen, (double)(clock() - t0) / CLOCKS_PER_SEC); }
        if (plen >= curlen) {
            /* accept, keep snapshot */
        } else {
            double d = plen - curlen;
            if (rnd01() < exp(d / T)) { /* accept */ }
            else restore();
        }
    }
    fprintf(stderr, "FINAL %d iters %ld\n", bestlen, it);
    return 0;
}
