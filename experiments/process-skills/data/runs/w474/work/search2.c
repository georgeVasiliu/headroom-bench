#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
#define DIM 6

static int nbr[NV][DIM];
static int cnt[NV];
static int inpath[NV];
static int bestLen = 0;
static int bestPath[NV];
static unsigned long long rngState = 88172645463325252ULL;

static inline unsigned long long rnd(void) {
    rngState ^= rngState << 13; rngState ^= rngState >> 7; rngState ^= rngState << 17;
    return rngState;
}
static inline int rndInt(int n) { return (int)(rnd() % (unsigned long long)n); }
static inline double rndD(void) { return (double)(rnd() >> 11) / 9007199254740992.0; }

static int idx(int x, int y, int z) { return (x*NY + y)*NZ + z; }

static void buildGraph(void) {
    for (int x = 0; x < NX; x++) for (int y = 0; y < NY; y++) for (int z = 0; z < NZ; z++) {
        int v = idx(x,y,z), k = 0;
        nbr[v][k++] = idx((x+1)%NX, y, z);
        nbr[v][k++] = idx((x+NX-1)%NX, y, z);
        nbr[v][k++] = idx(x, (y+1)%NY, z);
        nbr[v][k++] = idx(x, (y+NY-1)%NY, z);
        nbr[v][k++] = idx(x, y, (z+1)%NZ);
        nbr[v][k++] = idx(x, y, (z+NZ-1)%NZ);
    }
}

static void addVert(int v) { inpath[v] = 1; for (int i = 0; i < DIM; i++) cnt[nbr[v][i]]++; }
static void remVert(int v) { inpath[v] = 0; for (int i = 0; i < DIM; i++) cnt[nbr[v][i]]--; }

static void writePath(const char *fn, int len, int *p) {
    FILE *f = fopen(fn, "w");
    for (int i = 0; i < len; i++) {
        int v = p[i];
        int x = v/(NY*NZ), r = v%(NY*NZ), y = r/NZ, z = r%NZ;
        fprintf(f, "%d %d %d\n", x, y, z);
    }
    fclose(f);
}

static void saveBest(int len, int *p) {
    if (len <= bestLen) return;
    bestLen = len;
    memcpy(bestPath, p, sizeof(int)*len);
    writePath("/work/best.txt", len, p);
    fprintf(stderr, "best %d\n", len);
}

static int onwardCount(int u, int e) {
    int c = 0;
    for (int i = 0; i < DIM; i++) {
        int w = nbr[u][i];
        if (w == e) continue;
        if (!inpath[w] && cnt[w] == 0) c++;
    }
    return c;
}

/* extend greedily from tail of p; returns new len */
static int extendTail(int *p, int len, int pmin) {
    for (;;) {
        int e = p[len-1];
        int cand[8], nc = 0;
        for (int i = 0; i < DIM; i++) {
            int u = nbr[e][i];
            if (!inpath[u] && cnt[u] == 1) cand[nc++] = u;
        }
        if (nc == 0) return len;
        int chosen;
        if (nc == 1) chosen = cand[0];
        else if (rndInt(100) < pmin) {
            int bests[8], nbs = 0, bs = 1000;
            for (int i = 0; i < nc; i++) {
                int s = onwardCount(cand[i], e);
                if (s < bs) { bs = s; nbs = 0; bests[nbs++] = cand[i]; }
                else if (s == bs) bests[nbs++] = cand[i];
            }
            chosen = bests[rndInt(nbs)];
        } else chosen = cand[rndInt(nc)];
        p[len++] = chosen;
        addVert(chosen);
    }
}

/* extend both ends until stuck */
static int extendBoth(int *p, int len, int pmin) {
    len = extendTail(p, len, pmin);
    /* reverse, extend, reverse back */
    for (int i = 0, j = len-1; i < j; i++, j--) { int t = p[i]; p[i] = p[j]; p[j] = t; }
    len = extendTail(p, len, pmin);
    for (int i = 0, j = len-1; i < j; i++, j--) { int t = p[i]; p[i] = p[j]; p[j] = t; }
    return len;
}

static void clearPath(void) { memset(cnt, 0, sizeof(cnt)); memset(inpath, 0, sizeof(inpath)); }

static int curPath[NV], curLen = 0;

int main(int argc, char **argv) {
    double tlim = (argc > 1) ? atof(argv[1]) : 10.0;
    int pmin = (argc > 2) ? atoi(argv[2]) : 85;
    double T0 = (argc > 3) ? atof(argv[3]) : 3.0;
    if (argc > 4) rngState = (unsigned long long)atoll(argv[4]) * 2654435761ULL + 12345ULL;
    buildGraph();
    clock_t t0 = clock();

    long iter = 0, acc = 0;
    int buf[NV];
    /* init: random greedy */
    clearPath();
    int start = rndInt(NV);
    curPath[0] = start; addVert(start);
    curLen = extendBoth(curPath, 1, pmin);
    saveBest(curLen, curPath);
    while (((double)(clock()-t0)/CLOCKS_PER_SEC) < tlim) {
        iter++;
        double frac = ((double)(clock()-t0)/CLOCKS_PER_SEC)/tlim;
        double T = T0 * (1.0 - frac) + 0.05;
        int len = curLen;
        memcpy(buf, curPath, sizeof(int)*len);
        /* truncate at random point */
        int keep;
        int r = rndInt(100);
        if (r < 40) keep = len - 1 - rndInt(1 + len/6);
        else if (r < 80) keep = len/2 + rndInt(len/2 + 1);
        else keep = 1 + rndInt(len);
        if (keep < 1) keep = 1;
        for (int i = keep; i < len; i++) remVert(buf[i]);
        len = keep;
        len = extendBoth(buf, len, pmin);
        if (len >= curLen || rndD() < exp((len - curLen)/T)) {
            if (len > curLen) acc++;
            memcpy(curPath, buf, sizeof(int)*len);
            curLen = len;
        }
        if (curLen == bestLen) saveBest(curLen, curPath);
        else saveBest(curLen, curPath);
        /* occasional restart */
        if (iter % 20000 == 0) {
            for (int i = 0; i < curLen; i++) remVert(curPath[i]);
            int s = rndInt(NV);
            curPath[0] = s; addVert(s);
            curLen = extendBoth(curPath, 1, pmin);
        }
    }
    fprintf(stderr, "iters %ld acc %ld best %d\n", iter, acc, bestLen);
    printf("%d\n", bestLen);
    return 0;
}
