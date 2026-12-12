#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
#define DIM 6

static int nbr[NV][DIM];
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

typedef struct {
    int16_t len;
    int16_t freec;
    uint16_t path[NV];
    uint8_t inpath[NV];
    uint8_t cnt[NV];
} State;

static State *pool, *pool2;
static long long scoreArr[4096];
static int heapSize, W;
static State *heapState[4096];
static long long heapScore[4096];
static int scoreMode = 0;

static void heapSwap(int i, int j) {
    State *ts = heapState[i]; heapState[i] = heapState[j]; heapState[j] = ts;
    long long tq = heapScore[i]; heapScore[i] = heapScore[j]; heapScore[j] = tq;
}
static void heapUp(int i) {
    while (i > 0) { int p = (i-1)/2; if (heapScore[p] > heapScore[i]) { heapSwap(p,i); i = p; } else break; }
}
static void heapDown(int i) {
    for (;;) {
        int l = 2*i+1, r = l+1, s = i;
        if (l < heapSize && heapScore[l] < heapScore[s]) s = l;
        if (r < heapSize && heapScore[r] < heapScore[s]) s = r;
        if (s == i) break;
        heapSwap(i,s); i = s;
    }
}
static void offer(State *child, long long score) {
    if (heapSize < W) {
        memcpy(heapState[heapSize], child, sizeof(State));
        heapScore[heapSize] = score;
        heapSize++;
        heapUp(heapSize-1);
    } else if (score > heapScore[0]) {
        memcpy(heapState[0], child, sizeof(State));
        heapScore[0] = score;
        heapDown(0);
    }
}

int main(int argc, char **argv) {
    double tlim = (argc > 1) ? atof(argv[1]) : 10.0;
    W = (argc > 2) ? atoi(argv[2]) : 200;
    scoreMode = (argc > 3) ? atoi(argv[3]) : 0;
    if (argc > 4) rngState = (unsigned long long)atoll(argv[4]) * 2654435761ULL + 12345ULL;
    buildGraph();
    pool = malloc(sizeof(State)*(W+1));
    pool2 = malloc(sizeof(State)*(W+1));
    for (int i = 0; i <= W; i++) { heapState[i] = pool2 + i; }
    clock_t t0 = clock();
    int runs = 0;
    while ((double)(clock()-t0)/CLOCKS_PER_SEC < tlim) {
        runs++;
        /* init pool with single random vertex */
        State *s = &pool[0];
        memset(s->inpath, 0, NV); memset(s->cnt, 0, NV);
        int start = rndInt(NV);
        s->path[0] = start; s->len = 1; s->inpath[start] = 1;
        for (int i = 0; i < DIM; i++) s->cnt[nbr[start][i]]++;
        s->freec = 0;
        for (int v = 0; v < NV; v++) if (!s->inpath[v] && s->cnt[v]==0) s->freec++;
        int npool = 1;
        int curLen = 1;
        saveBest(curLen, (int*)s->path);
        for (;;) {
            heapSize = 0;
            int anyChild = 0;
            for (int pi = 0; pi < npool; pi++) {
                State *st = &pool[pi];
                int e = st->path[st->len-1];
                int cand[8], nc = 0;
                for (int i = 0; i < DIM; i++) {
                    int u = nbr[e][i];
                    if (!st->inpath[u] && st->cnt[u] == 1) cand[nc++] = u;
                }
                if (nc == 0) continue;
                for (int ci = 0; ci < nc; ci++) {
                    int u = cand[ci];
                    static State child;
                    memcpy(&child, st, sizeof(State));
                    child.path[child.len] = u; child.len++;
                    child.inpath[u] = 1;
                    int freed = 1;
                    for (int i = 0; i < DIM; i++) {
                        int w = nbr[u][i];
                        if (child.cnt[w] == 0) freed++;
                        child.cnt[w]++;
                    }
                    child.freec -= freed;
                    /* count candidates at new end */
                    int nc2 = 0;
                    for (int i = 0; i < DIM; i++) {
                        int w = nbr[u][i];
                        if (w != e && !child.inpath[w] && child.cnt[w] == 1) nc2++;
                    }
                    long long sc;
                    if (scoreMode == 0) sc = (long long)child.freec*16 + rndInt(16);
                    else if (scoreMode == 1) sc = -(long long)nc2*16 + rndInt(16);
                    else sc = (long long)child.freec*16 - (long long)nc2*8 + rndInt(16);
                    offer(&child, sc);
                    anyChild = 1;
                }
            }
            if (!anyChild || heapSize == 0) break;
            /* swap pools */
            State *t = pool; pool = pool2; pool2 = t;
            for (int i = 0; i <= W; i++) heapState[i] = pool2 + i;
            npool = heapSize;
            curLen++;
            if (npool > 0) saveBest(pool[0].len, (int*)pool[0].path);
        }
    }
    fprintf(stderr, "runs %d best %d\n", runs, bestLen);
    printf("%d\n", bestLen);
    return 0;
}
