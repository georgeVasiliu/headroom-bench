#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 504
static int nbr[N][6];

static int idx3(int x, int y, int z) { return (x * 8 + y) * 9 + z; }
static void coords(int i, int *x, int *y, int *z) {
    *z = i % 9; i /= 9; *y = i % 8; *x = i / 8;
}

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void) {
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs;
}
static inline double rnd01(void) { return (rnd() >> 11) * (1.0 / 9007199254740992.0); }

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
static inline void uninsert(int u, int v, int w) {
    nxt[u] = v; prv[v] = u; inpath[w] = 0; nxt[w] = -1; prv[w] = -1; plen--;
    for (int k = 0; k < 6; k++) cnt[nbr[w][k]]--;
}

typedef struct { int cnt[N], nxt[N], prv[N], inpath[N]; int head, tail, plen; } Snap;
static Snap snapbuf, bestsnap;
static inline void snap_to(Snap *s) {
    memcpy(s->cnt, cnt, sizeof cnt); memcpy(s->nxt, nxt, sizeof nxt);
    memcpy(s->prv, prv, sizeof prv); memcpy(s->inpath, inpath, sizeof inpath);
    s->head = head; s->tail = tail; s->plen = plen;
}
static inline void restore_from(Snap *s) {
    memcpy(cnt, s->cnt, sizeof cnt); memcpy(nxt, s->nxt, sizeof nxt);
    memcpy(prv, s->prv, sizeof prv); memcpy(inpath, s->inpath, sizeof inpath);
    head = s->head; tail = s->tail; plen = s->plen;
}

static int bestlen = 0;
static int checkpath(int *bp, int n) {
    static int pos[N];
    for (int j = 0; j < N; j++) pos[j] = -1;
    for (int j = 0; j < n; j++) { if (pos[bp[j]] >= 0) return 0; pos[bp[j]] = j; }
    for (int j = 0; j + 1 < n; j++) {
        int ok = 0;
        for (int k = 0; k < 6; k++) if (nbr[bp[j]][k] == bp[j + 1]) ok = 1;
        if (!ok) return 0;
    }
    for (int j = 0; j < n; j++)
        for (int k = 0; k < 6; k++) {
            int q = pos[nbr[bp[j]][k]];
            if (q >= 0 && q != j - 1 && q != j + 1) return 0;
        }
    return 1;
}
static void save(const char *fn) {
    int v = head, i = 0, bp[N];
    while (v >= 0) { bp[i++] = v; v = nxt[v]; }
    if (!checkpath(bp, i)) { fprintf(stderr, "BADPATH plen=%d walked=%d\n", plen, i); return; }
    FILE *f = fopen(fn, "w");
    for (int j = 0; j < i; j++) {
        int x, y, z; coords(bp[j], &x, &y, &z);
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

/* ---- DFS repair ---- */
static long budget;
static int dfsbest;
static int dfsnodes;

#define MAXMV 20
static int mvtype[MAXMV], mva[MAXMV], mvb[MAXMV], mvc[MAXMV], mvscore[MAXMV];
static double mvkey[MAXMV];

static int ord[MAXMV];

static void dfs(void) {
    dfsnodes++;
    if (plen > dfsbest) { dfsbest = plen; snap_to(&bestsnap); }
    if (--budget <= 0) return;
    int nm = 0;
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
                mvtype[nm] = f; mva[nm] = w; mvscore[nm] = o;
                mvkey[nm] = o + rnd01() * 0.9;
                nm++;
            }
        }
    }
    if (nm == 0) {
        for (int w = 0; w < N; w++) {
            if (inpath[w] || cnt[w] != 2) continue;
            int a = -1, b = -1;
            for (int j = 0; j < 6; j++) {
                int u = nbr[w][j];
                if (inpath[u]) { if (a < 0) a = u; else b = u; }
            }
            if (a >= 0 && b >= 0) {
                if (nxt[a] == b || nxt[b] == a) {
                    int u = (nxt[a] == b) ? a : b, v = (nxt[a] == b) ? b : a;
                    mvtype[nm] = 2; mva[nm] = u; mvb[nm] = v; mvc[nm] = w;
                    mvkey[nm] = rnd01() * 0.5;
                    nm++;
                    if (nm >= MAXMV) break;
                }
            }
        }
    }
    if (nm == 0) return;
    /* sort by key ascending (simple insertion sort) */
    for (int i = 1; i < nm; i++) {
        double kk = mvkey[i];
        int t[MAXMV], aa[MAXMV], bb[MAXMV], cc[MAXMV], ss[MAXMV];
        /* copy element i */
        int j = i - 1;
        int et = mvtype[i], ea = mva[i], eb = mvb[i], ec = mvc[i], es = mvscore[i];
        while (j >= 0 && mvkey[j] > kk) {
            mvkey[j + 1] = mvkey[j]; mvtype[j + 1] = mvtype[j];
            mva[j + 1] = mva[j]; mvb[j + 1] = mvb[j]; mvc[j + 1] = mvc[j]; mvscore[j + 1] = mvscore[j];
            j--;
        }
        mvkey[j + 1] = kk; mvtype[j + 1] = et; mva[j + 1] = ea; mvb[j + 1] = eb; mvc[j + 1] = ec; mvscore[j + 1] = es;
    }
    for (int i = 0; i < nm; i++) {
        if (budget <= 0) return;
        int t = mvtype[i], a = mva[i], b = mvb[i], c = mvc[i];
        if (t == 0) {
            if (inpath[a] || cnt[a] != 1) continue;
            push_front(a); dfs(); if (budget <= 0) return; pop_front();
        } else if (t == 1) {
            if (inpath[a] || cnt[a] != 1) continue;
            push_back(a); dfs(); if (budget <= 0) return; pop_back();
        } else {
            if (inpath[c] || cnt[c] != 2 || nxt[a] != b) continue;
            insert_between(a, b, c); dfs(); if (budget <= 0) return; uninsert(a, b, c);
        }
    }
}

int main(int argc, char **argv) {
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
    const char *out = (argc > 3) ? argv[3] : "/work/bestC2.txt";
    const char *initf = (argc > 4) ? argv[4] : NULL;
    rs = 88172645463325252ULL ^ (unsigned long long)(seed * 2654435761ULL + 12345);
    for (int i = 0; i < 20; i++) rnd();

    clock_t t0 = clock();
    head = tail = -1; plen = 0;
    for (int i = 0; i < N; i++) { cnt[i] = 0; nxt[i] = prv[i] = -1; inpath[i] = 0; }
    if (!(initf && load(initf))) {
        push_back((int)(rnd() % N));
        budget = 200000; dfsbest = 0; dfs();
        restore_from(&bestsnap);
    }
    save(out);
    fprintf(stderr, "init %d\n", bestlen);

    double T = 1.5;
    long it = 0;
    while ((double)(clock() - t0) / CLOCKS_PER_SEC < tlimit) {
        it++;
        snap_to(&snapbuf);
        int curlen = plen;
        double u = rnd01();
        int k;
        if (u < 0.45) k = 1 + (int)(-log(rnd01()) * 2.0);
        else if (u < 0.8) k = 1 + (int)(rnd01() * 12);
        else k = 1 + (int)(rnd01() * (curlen / 2 + 1));
        if (k > curlen - 1) k = curlen - 1;
        if (k < 1) k = 1;
        int endsel = (int)(rnd() % 2);
        double w = rnd01();
        if (w < 0.45) {
            /* keep random contiguous segment */
            int i = (int)(rnd() % plen);
            int seglen = 1 + (int)(rnd01() * (plen - i));
            for (int t = 0; t < i; t++) pop_front();
            while (plen > seglen) pop_back();
        } else if (w < 0.55) {
            int k1 = k / 2, k2 = k - k1;
            for (int i = 0; i < k1 && plen > 1; i++) pop_front();
            for (int i = 0; i < k2 && plen > 1; i++) pop_back();
        } else {
            for (int i = 0; i < k && plen > 1; i++) { if (endsel) pop_front(); else pop_back(); }
        }
        dfsbest = 0; dfsnodes = 0;
        budget = 300 + (long)(rnd01() * 6000);
        dfs();
        restore_from(&bestsnap);
        if (plen > bestlen) { save(out); fprintf(stderr, "it %ld len %d t=%.1f\n", it, bestlen, (double)(clock() - t0) / CLOCKS_PER_SEC); }
        if (plen >= curlen) {
            /* accept */
        } else {
            double d = plen - curlen;
            if (rnd01() < exp(d / T)) { /* accept */ }
            else restore_from(&snapbuf);
        }
    }
    fprintf(stderr, "FINAL %d iters %ld\n", bestlen, it);
    return 0;
}
