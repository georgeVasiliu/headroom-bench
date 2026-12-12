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
static int inpath[NV];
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

static int pathArr[NV];
static long long nodes = 0, nodeLimit = 0;
static int noise = 2;

static void dfs(int len) {
    if (len > bestLen) saveBest(len, pathArr);
    if (nodes >= nodeLimit) return;
    int e = pathArr[len-1];
    int cand[8], sc[8], nc = 0;
    for (int i = 0; i < DIM; i++) {
        int u = nbr[e][i];
        if (!inpath[u] && cnt[u] == 1) { cand[nc] = u; sc[nc] = onwardCount(u, e); nc++; }
    }
    if (nc == 0) return;
    int key[8], val[8];
    for (int i = 0; i < nc; i++) { key[i] = sc[i]*(1+noise) + (noise ? rndInt(noise+1) : 0); val[i] = cand[i]; }
    for (int i = 1; i < nc; i++) {
        int k = key[i], v = val[i], j = i-1;
        while (j >= 0 && key[j] > k) { key[j+1] = key[j]; val[j+1] = val[j]; j--; }
        key[j+1] = k; val[j+1] = v;
    }
    for (int i = 0; i < nc; i++) {
        int u = val[i];
        nodes++;
        pathArr[len] = u; addVert(u);
        dfs(len+1);
        remVert(u);
        if (nodes >= nodeLimit) return;
    }
}

static void clearPath(void) { memset(cnt, 0, sizeof(cnt)); memset(inpath, 0, sizeof(inpath)); }

static int buf[NV];

int main(int argc, char **argv) {
    double tlim = (argc > 1) ? atof(argv[1]) : 10.0;
    long long perRun = (argc > 2) ? atoll(argv[2]) : 300000;
    noise = (argc > 3) ? atoi(argv[3]) : 2;
    if (argc > 4) rngState = (unsigned long long)atoll(argv[4]) * 2654435761ULL + 12345ULL;
    buildGraph();
    clock_t t0 = clock();
    long runs = 0;
    int mode = 0;
    /* first: plain random DFS to bootstrap */
    while ((double)(clock()-t0)/CLOCKS_PER_SEC < tlim) {
        runs++;
        int useLns;
        if (bestLen < 20) useLns = 0;
        else useLns = (rndInt(100) < 85);
        int startLen;
        if (useLns) {
            int len = bestLen;
            int k;
            int r = rndInt(100);
            if (r < 45) k = len - 1 - rndInt(1 + (len < 70 ? len : 70));
            else if (r < 80) k = 1 + rndInt(len);
            else k = len/2 + rndInt(len - len/2);
            if (k < 1) k = 1;
            memcpy(buf, bestPath, sizeof(int)*k);
            /* sometimes reverse */
            if (rndInt(100) < 25) {
                for (int i = 0, j = k-1; i < j; i++, j--) { int t = buf[i]; buf[i] = buf[j]; buf[j] = t; }
            }
            startLen = k;
        } else {
            buf[0] = rndInt(NV);
            startLen = 1;
        }
        clearPath();
        for (int i = 0; i < startLen; i++) { pathArr[i] = buf[i]; addVert(buf[i]); }
        nodes = 0; nodeLimit = perRun;
        dfs(startLen);
    }
    fprintf(stderr, "runs %ld best %d\n", runs, bestLen);
    printf("%d\n", bestLen);
    return 0;
}
