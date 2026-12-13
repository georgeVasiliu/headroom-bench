#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
#define DIM 6

static int nbr[NV][DIM];
static int cnt[NV];
static int path[NV], inpath[NV];
static int bestLen = 0;
static int bestPath[NV];
static unsigned long long rngState = 88172645463325252ULL;

static inline unsigned long long rnd(void) {
    rngState ^= rngState << 13; rngState ^= rngState >> 7; rngState ^= rngState << 17;
    return rngState;
}
static inline int rndInt(int n) { return (int)(rnd() % (unsigned long long)n); }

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

static void addVert(int v) {
    inpath[v] = 1;
    for (int i = 0; i < DIM; i++) cnt[nbr[v][i]]++;
}
static void remVert(int v) {
    inpath[v] = 0;
    for (int i = 0; i < DIM; i++) cnt[nbr[v][i]]--;
}

static void saveBest(int len, int *p) {
    if (len <= bestLen) return;
    bestLen = len;
    memcpy(bestPath, p, sizeof(int)*len);
    FILE *f = fopen("/work/best.txt", "w");
    for (int i = 0; i < len; i++) {
        int v = p[i];
        int x = v/(NY*NZ), r = v%(NY*NZ), y = r/NZ, z = r%NZ;
        fprintf(f, "%d %d %d\n", x, y, z);
    }
    fclose(f);
    fprintf(stderr, "best %d\n", len);
}

/* number of onward options if we add u (u adjacent to prev end e, not in path, cnt[u]==1) */
static int onwardCount(int u, int e) {
    int c = 0;
    for (int i = 0; i < DIM; i++) {
        int w = nbr[u][i];
        if (w == e) continue;
        if (!inpath[w] && cnt[w] == 0) c++;
    }
    return c;
}

/* greedy extend from end; returns new length. mode: 0 = min onward (warnsdorff),
   with randomization: choose min with prob, else random among candidates */
static int extendGreedy(int *p, int len, int warm, int pmin) {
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
        else {
            int bests[8], nbs = 0, bs = 1000;
            for (int i = 0; i < nc; i++) {
                int s = onwardCount(cand[i], e);
                if (s < bs) { bs = s; nbs = 0; bests[nbs++] = cand[i]; }
                else if (s == bs) bests[nbs++] = cand[i];
            }
            if (rndInt(100) < pmin) chosen = bests[rndInt(nbs)];
            else chosen = cand[rndInt(nc)];
        }
        p[len++] = chosen;
        addVert(chosen);
    }
}

static void clearPath(void) {
    memset(cnt, 0, sizeof(cnt));
    memset(inpath, 0, sizeof(inpath));
}

int main(int argc, char **argv) {
    double tlim = (argc > 1) ? atof(argv[1]) : 10.0;
    int pmin = (argc > 2) ? atoi(argv[2]) : 90;
    if (argc > 3) rngState = (unsigned long long)atoll(argv[3]) * 2654435761ULL + 12345ULL;
    buildGraph();
    clock_t t0 = clock();
    long iter = 0;
    int buf[NV];
    while ((double)(clock()-t0)/CLOCKS_PER_SEC < tlim) {
        iter++;
        clearPath();
        int start = rndInt(NV);
        buf[0] = start;
        addVert(start);
        int len = extendGreedy(buf, 1, 0, pmin);
        saveBest(len, buf);
        /* remove all */
        for (int i = 0; i < len; i++) remVert(buf[i]);
    }
    fprintf(stderr, "iters %ld best %d\n", iter, bestLen);
    printf("%d\n", bestLen);
    return 0;
}
