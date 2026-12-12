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
#define MAXW 4096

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

static State *pool, *pool2, *heapState[MAXW+1], *scratch;
static long long heapScore[MAXW+1];
static int heapSize, W;
static int scoreMode = 2;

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

/* run a beam search starting from given seed path (already valid induced path) */
static int runBeam(int *seed, int seedLen) {
    State *s = &pool[0];
    memset(s->inpath, 0, NV); memset(s->cnt, 0, NV);
    s->len = seedLen;
    for (int i = 0; i < seedLen; i++) {
        int v = seed[i];
        s->path[i] = v; s->inpath[v] = 1;
        for (int k = 0; k < DIM; k++) s->cnt[nbr[v][k]]++;
    }
    int fc = 0;
    for (int v = 0; v < NV; v++) if (!s->inpath[v] && s->cnt[v]==0) fc++;
    s->freec = fc;
    int npool = 1;
    int curLen = seedLen;
    for (;;) {
        heapSize = 0;
        for (int pi = 0; pi < npool; pi++) {
            State *st = &pool[pi];
            int e = st->path[st->len-1];
            int cand[8], nc = 0;
            for (int i = 0; i < DIM; i++) {
                int u = nbr[e][i];
                if (!st->inpath[u] && st->cnt[u] == 1) cand[nc++] = u;
            }
            for (int ci = 0; ci < nc; ci++) {
                int u = cand[ci];
                memcpy(scratch, st, sizeof(State));
                scratch->path[scratch->len] = u; scratch->len++;
                scratch->inpath[u] = 1;
                int freed = 1;
                for (int i = 0; i < DIM; i++) {
                    int w = nbr[u][i];
                    if (scratch->cnt[w] == 0) freed++;
                    scratch->cnt[w]++;
                }
                scratch->freec -= freed;
                int nc2 = 0;
                for (int i = 0; i < DIM; i++) {
                    int w = nbr[u][i];
                    if (w != e && !scratch->inpath[w] && scratch->cnt[w] == 1) nc2++;
                }
                long long sc;
                if (scoreMode == 0) sc = (long long)scratch->freec*16 + rndInt(16);
                else if (scoreMode == 1) sc = -(long long)nc2*16 + rndInt(16);
                else if (scoreMode == 2) sc = (long long)scratch->freec*16 - (long long)nc2*8 + rndInt(16);
                else sc = (long long)scratch->freec*16 - (long long)nc2*16 + rndInt(16);
                offer(scratch, sc);
            }
        }
        if (heapSize == 0) break;
        State *t = pool; pool = pool2; pool2 = t;
        for (int i = 0; i <= W; i++) heapState[i] = pool2 + i;
        npool = heapSize;
        curLen++;
    }
    return curLen;
}

static int loadBest(const char *fn) {
    FILE *f = fopen(fn, "r");
    if (!f) return 0;
    int n = 0, x, y, z;
    while (fscanf(f, "%d %d %d", &x, &y, &z) == 3) {
        bestPath[n++] = idx(x, y, z);
        if (n >= NV) break;
    }
    fclose(f);
    bestLen = n;
    return n;
}

static int cnt2[NV], ip2[NV];
static int finishBi(int *p, int len) {
    memset(cnt2, 0, sizeof(cnt2)); memset(ip2, 0, sizeof(ip2));
    for (int i = 0; i < len; i++) { int v = p[i]; ip2[v] = 1; for (int k = 0; k < DIM; k++) cnt2[nbr[v][k]]++; }
    for (int pass = 0; pass < 2; pass++) {
        for (;;) {
            int e = p[len-1], cand[8], nc = 0;
            for (int i = 0; i < DIM; i++) { int u = nbr[e][i]; if (!ip2[u] && cnt2[u] == 1) cand[nc++] = u; }
            if (nc == 0) break;
            int chosen = cand[0];
            if (nc > 1) {
                int bs = 1000, nbs = 0, bests[8];
                for (int i = 0; i < nc; i++) {
                    int sc = 0;
                    for (int j = 0; j < DIM; j++) { int w = nbr[cand[i]][j]; if (w != e && !ip2[w] && cnt2[w] == 0) sc++; }
                    if (sc < bs) { bs = sc; nbs = 0; bests[nbs++] = cand[i]; }
                    else if (sc == bs) bests[nbs++] = cand[i];
                }
                chosen = bests[rndInt(nbs)];
            }
            p[len++] = chosen; ip2[chosen] = 1;
            for (int i = 0; i < DIM; i++) cnt2[nbr[chosen][i]]++;
        }
        for (int i = 0, j = len-1; i < j; i++, j--) { int t = p[i]; p[i] = p[j]; p[j] = t; }
    }
    return len;
}

int main(int argc, char **argv) {
    double tlim = (argc > 1) ? atof(argv[1]) : 10.0;
    W = (argc > 2) ? atoi(argv[2]) : 200;
    scoreMode = (argc > 3) ? atoi(argv[3]) : 2;
    int seedProb = (argc > 4) ? atoi(argv[4]) : 80;
    if (argc > 5) rngState = (unsigned long long)atoll(argv[5]) * 2654435761ULL + 12345ULL;
    if (W > MAXW) W = MAXW;
    buildGraph();
    pool = malloc(sizeof(State)*(W+1));
    pool2 = malloc(sizeof(State)*(W+1));
    scratch = malloc(sizeof(State));
    for (int i = 0; i <= W; i++) heapState[i] = pool2 + i;
    loadBest("/work/best.txt");
    fprintf(stderr, "loaded %d\n", bestLen);
    clock_t t0 = clock();
    int runs = 0;
    int seed[NV];
    while ((double)(clock()-t0)/CLOCKS_PER_SEC < tlim) {
        runs++;
        int seedLen;
        if (bestLen < 10 || rndInt(100) >= seedProb) {
            seed[0] = rndInt(NV);
            seedLen = 1;
        } else {
            int len = bestLen;
            int k;
            int r = rndInt(100);
            if (r < 40) k = len - 1 - rndInt(1 + (len < 60 ? len : 60));
            else if (r < 75) k = 1 + rndInt(len);
            else k = len/2 + rndInt(len - len/2);
            if (k < 1) k = 1;
            memcpy(seed, bestPath, sizeof(int)*k);
            seedLen = k;
            if (rndInt(100) < 20) {
                for (int i = 0, j = k-1; i < j; i++, j--) { int t = seed[i]; seed[i] = seed[j]; seed[j] = t; }
            }
        }
        int res = runBeam(seed, seedLen);
        {
            int tmp[NV];
            for (int i = 0; i < res; i++) tmp[i] = pool[0].path[i];
            int fl = finishBi(tmp, res);
            saveBest(fl, tmp);
        }
    }
    fprintf(stderr, "runs %d best %d\n", runs, bestLen);
    printf("%d\n", bestLen);
    return 0;
}
