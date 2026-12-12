#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define CELLS (N*N)
#define MAXPL 60000
#define MAXN (CELLS + MAXPL*7 + 16)

static int plcell[MAXPL][7];
static int npl = 0;
static int rowpl[MAXN];

static int L[MAXN], Rr[MAXN], Uu[MAXN], Dd[MAXN], cc[MAXN], sz[CELLS + 1];
static int nn = 0;

static int solrow[512], soln = 0;
static int bestsol[512], bestn = -1;
static long long nodecnt = 0;
static clock_t t0;
static double tlimit = 30.0;
static int timeout = 0;
static int Ucount;
static int maxdepth=0;
static int part[512],partn=0;
static int useMRV=1;
static unsigned long long rs = 88172645463325252ULL;

static unsigned rnd(void) {
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
    return (unsigned)(rs >> 32);
}

static int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int shapes[8][7][2];
static int nsh = 0;

static void norm7(int s[7][2]) {
    int mx = 100, my = 100;
    for (int i = 0; i < 7; i++) { if (s[i][0] < mx) mx = s[i][0]; if (s[i][1] < my) my = s[i][1]; }
    for (int i = 0; i < 7; i++) { s[i][0] -= mx; s[i][1] -= my; }
    for (int i = 0; i < 7; i++) for (int j = i + 1; j < 7; j++)
        if (s[i][0] > s[j][0] || (s[i][0] == s[j][0] && s[i][1] > s[j][1])) {
            int a = s[i][0], b = s[i][1]; s[i][0] = s[j][0]; s[i][1] = s[j][1]; s[j][0] = a; s[j][1] = b;
        }
}

static int same7(int a[7][2], int b[7][2]) {
    for (int i = 0; i < 7; i++) if (a[i][0] != b[i][0] || a[i][1] != b[i][1]) return 0;
    return 1;
}

static void addshape(int s[7][2]) {
    norm7(s);
    for (int i = 0; i < nsh; i++) if (same7(shapes[i], s)) return;
    for (int i = 0; i < 7; i++) { shapes[nsh][i][0] = s[i][0]; shapes[nsh][i][1] = s[i][1]; }
    nsh++;
}

static void buildplacements(void) {
    int cur[7][2], refl[7][2], tmp[7][2];
    for (int i = 0; i < 7; i++) { cur[i][0] = base[i][0]; cur[i][1] = base[i][1]; }
    for (int r = 0; r < 4; r++) {
        for (int i = 0; i < 7; i++) { tmp[i][0] = cur[i][1]; tmp[i][1] = -cur[i][0]; }
        for (int i = 0; i < 7; i++) { cur[i][0] = tmp[i][0]; cur[i][1] = tmp[i][1]; }
        for (int i = 0; i < 7; i++) { tmp[i][0] = cur[i][0]; tmp[i][1] = cur[i][1]; }
        addshape(tmp);
        for (int i = 0; i < 7; i++) { refl[i][0] = -cur[i][0]; refl[i][1] = cur[i][1]; }
        addshape(refl);
    }
    for (int s = 0; s < nsh; s++) {
        int w = 0, h = 0;
        for (int i = 0; i < 7; i++) {
            if (shapes[s][i][0] + 1 > w) w = shapes[s][i][0] + 1;
            if (shapes[s][i][1] + 1 > h) h = shapes[s][i][1] + 1;
        }
        for (int dy = 0; dy + h <= N; dy++) for (int dx = 0; dx + w <= N; dx++) {
            for (int i = 0; i < 7; i++)
                plcell[npl][i] = (shapes[s][i][1] + dy) * N + (shapes[s][i][0] + dx);
            npl++;
        }
    }
}

/* ---------- DLX ---------- */
static void cover(int c) {
    Rr[L[c]] = Rr[c]; L[Rr[c]] = L[c];
    for (int i = Dd[c]; i != c; i = Dd[i])
        for (int j = Rr[i]; j != i; j = Rr[j]) {
            Uu[Dd[j]] = Uu[j]; Dd[Uu[j]] = Dd[j]; sz[cc[j]]--;
        }
}
static void uncover(int c) {
    for (int i = Uu[c]; i != c; i = Uu[i])
        for (int j = L[i]; j != i; j = L[j]) {
            sz[cc[j]]++; Uu[Dd[j]] = j; Dd[Uu[j]] = j;
        }
    Rr[L[c]] = c; L[Rr[c]] = c;
}

static int perm[MAXPL];

static void builddlx(void) {
    for (int i = 0; i <= CELLS; i++) { L[i] = i - 1; Rr[i] = i + 1; Uu[i] = i; Dd[i] = i; cc[i] = i; sz[i] = 0; }
    L[0] = CELLS; Rr[CELLS] = 0;
    nn = CELLS + 1;
    for (int i = 0; i < npl; i++) perm[i] = i;
    for (int i = npl - 1; i > 0; i--) { int j = (int)(rnd() % (unsigned)(i + 1)); int t = perm[i]; perm[i] = perm[j]; perm[j] = t; }
    for (int q = 0; q < npl; q++) {
        int p = perm[q];
        int first = -1, prev = -1;
        for (int k = 0; k < 7; k++) {
            int c = plcell[p][k] + 1;
            int node = nn++;
            cc[node] = c; rowpl[node] = p;
            Uu[node] = Uu[c]; Dd[node] = c; Dd[Uu[c]] = node; Uu[c] = node; sz[c]++;
            if (first < 0) first = node; else { Rr[prev] = node; L[node] = prev; }
            prev = node;
        }
        Rr[prev] = first; L[first] = prev;
    }
}

static int search(int holes) {
    if (Rr[0] == 0) {
        for (int i = 0; i < soln; i++) bestsol[i] = solrow[i];
        bestn = soln;
        return 1;
    }
    if ((nodecnt++ & 511) == 0 && (double)(clock() - t0) / CLOCKS_PER_SEC > tlimit) { timeout = 1; return 0; }
    if (Ucount % 7 > holes) return 0;
    if (soln > maxdepth) { maxdepth = soln; partn=soln; for(int i=0;i<soln;i++) part[i]=solrow[i]; }
    int bestc = -1, bestsz = 1000000000, ties = 0;
    if (!useMRV) { bestc = Rr[0]; bestsz = sz[bestc]; }
    else {
    for (int c = Rr[0]; c; c = Rr[c]) {
        int s = sz[c];
        if (s < bestsz) { bestsz = s; bestc = c; ties = 1; if (s == 0) break; }
        else if (s == bestsz) { ties++; if (rnd() % (unsigned)ties == 0) bestc = c; }
    }
    }
    if (bestsz == 0) {
        if (holes == 0) return 0;
        cover(bestc); Ucount--;
        int r = search(holes - 1);
        Ucount++; uncover(bestc);
        return r;
    }
    cover(bestc);
    for (int rn = Dd[bestc]; rn != bestc; rn = Dd[rn]) {
        for (int j = Rr[rn]; j != rn; j = Rr[j]) cover(cc[j]);
        solrow[soln++] = rowpl[rn]; Ucount -= 7;
        int r = search(holes);
        Ucount += 7; soln--;
        for (int j = L[rn]; j != rn; j = L[j]) uncover(cc[j]);
        if (r) { uncover(bestc); return 1; }
        if (timeout) { uncover(bestc); return 0; }
    }
    if (holes > 0) {
        Ucount--;
        int r = search(holes - 1);
        Ucount++;
        if (r) { uncover(bestc); return 1; }
    }
    uncover(bestc);
    return 0;
}

/* ---------- greedy ---------- */
static int csr_start[CELLS + 1];
static int *csr_list = NULL;
static int covered[CELLS];
static int order[CELLS];

static void buildcsr(void) {
    for (int i = 0; i <= CELLS; i++) csr_start[i] = 0;
    for (int p = 0; p < npl; p++) for (int k = 0; k < 7; k++) csr_start[plcell[p][k] + 1]++;
    for (int i = 0; i < CELLS; i++) csr_start[i + 1] += csr_start[i];
    csr_list = (int *)malloc(sizeof(int) * (size_t)(npl * 7));
    int *pos = (int *)malloc(sizeof(int) * CELLS);
    for (int i = 0; i < CELLS; i++) pos[i] = csr_start[i];
    for (int p = 0; p < npl; p++) for (int k = 0; k < 7; k++) csr_list[pos[plcell[p][k]]++] = p;
    free(pos);
}

static int greedy_run(void) {
    for (int i = 0; i < CELLS; i++) { covered[i] = 0; order[i] = i; }
    for (int i = CELLS - 1; i > 0; i--) { int j = (int)(rnd() % (unsigned)(i + 1)); int t = order[i]; order[i] = order[j]; order[j] = t; }
    int cnt = 0;
    int local[512];
    for (int oi = 0; oi < CELLS; oi++) {
        int c = order[oi];
        if (covered[c]) continue;
        int nf = 0, pick = -1;
        for (int q = csr_start[c]; q < csr_start[c + 1]; q++) {
            int p = csr_list[q];
            int ok = 1;
            for (int k = 0; k < 7; k++) if (covered[plcell[p][k]]) { ok = 0; break; }
            if (ok) { nf++; if (rnd() % (unsigned)nf == 0) pick = p; }
        }
        if (pick >= 0) {
            for (int k = 0; k < 7; k++) covered[plcell[pick][k]] = 1;
            local[cnt++] = pick;
        }
    }
    if (cnt > bestn) { bestn = cnt; for (int i = 0; i < cnt; i++) bestsol[i] = local[i]; }
    return cnt;
}

static void writeout(const char *path) {
    FILE *f = fopen(path, "w");
    if (!f) { printf("cannot open out\n"); return; }
    for (int i = 0; i < bestn; i++) {
        int p = bestsol[i];
        for (int k = 0; k < 7; k++) {
            int c = plcell[p][k];
            fprintf(f, "%d %d%s", c % N, c / N, k == 6 ? "\n" : " ");
        }
    }
    fclose(f);
}

int main(int argc, char **argv) {
    const char *mode = argc > 1 ? argv[1] : "dlx";
    if (!strcmp(mode,"scan")) { useMRV = 0; }
    int holes = argc > 2 ? atoi(argv[2]) : 4;
    tlimit = argc > 3 ? atof(argv[3]) : 30.0;
    if (argc > 4) rs = (unsigned long long)atoll(argv[4]) * 2862933555777941757ULL + 3037000493ULL;
    const char *out = argc > 5 ? argv[5] : "/work/sol.txt";
    t0 = clock();
    buildplacements();
    fprintf(stderr, "shapes=%d placements=%d\n", nsh, npl);
    if (!strcmp(mode, "greedy")) {
        buildcsr();
        long long iters = 0;
        while ((double)(clock() - t0) / CLOCKS_PER_SEC < tlimit) { greedy_run(); iters++; }
        fprintf(stderr, "greedy iters=%lld best=%d\n", iters, bestn);
        writeout(out);
        printf("BEST %d\n", bestn);
        return 0;
    }
    int attempt = 0;
    while ((double)(clock() - t0) / CLOCKS_PER_SEC < tlimit) {
        attempt++;
        builddlx();
        soln = 0; Ucount = CELLS; nodecnt = 0; timeout = 0; maxdepth = 0;
        int r = search(holes);
        fprintf(stderr, "attempt %d nodes=%lld result=%d best=%d maxdepth=%d\n", attempt, nodecnt, r, bestn, maxdepth);
        if(getenv("DUMP")){ for(int i=0;i<partn;i++){int p=part[i]; for(int k=0;k<7;k++) fprintf(stderr,"%d,%d ",plcell[p][k]%N,plcell[p][k]/N); fprintf(stderr,"\n");} }
        if (r) break;
    }
    if (bestn > 0) { writeout(out); printf("BEST %d\n", bestn); }
    else printf("NONE\n");
    return 0;
}
