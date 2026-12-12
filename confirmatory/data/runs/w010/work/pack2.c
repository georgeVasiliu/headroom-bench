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
static double deadline = 1e9;
static int timeout = 0;
static int Ucount;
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
    if ((nodecnt++ & 511) == 0 && (double)(clock() - t0) / CLOCKS_PER_SEC > deadline) { timeout = 1; return 0; }
    if (Ucount % 7 > holes) return 0;
    int bestc = Rr[0];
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
    double total = argc > 1 ? atof(argv[1]) : 30.0;
    int hstart = argc > 2 ? atoi(argv[2]) : 389;
    double slice = argc > 3 ? atof(argv[3]) : 2.0;
    if (argc > 4) rs = (unsigned long long)atoll(argv[4]) * 2862933555777941757ULL + 3037000493ULL;
    const char *out = argc > 5 ? argv[5] : "/work/sol.txt";
    t0 = clock();
    buildplacements();
    fprintf(stderr, "shapes=%d placements=%d\n", nsh, npl);
    int h = hstart;
    int bestholes = CELLS + 1;
    while ((double)(clock() - t0) / CLOCKS_PER_SEC < total) {
        double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
        deadline = el + slice;
        if (deadline > total) deadline = total;
        builddlx();
        soln = 0; Ucount = CELLS; nodecnt = 0; timeout = 0;
        int r = search(h);
        if (r) {
            int holes = CELLS - 7 * bestn;
            fprintf(stderr, "h=%d FOUND pieces=%d holes=%d nodes=%lld\n", h, bestn, holes, nodecnt);
            writeout(out);
            if (holes <= bestholes) { bestholes = holes; }
            h = holes - 7;
            if (h < 0) h = 0;
        } else {
            fprintf(stderr, "h=%d fail nodes=%lld%s\n", h, nodecnt, timeout ? " (timeout)" : "");
            h += 7;
            if (h > CELLS) break;
        }
        fflush(stderr);
    }
    if (bestn > 0) { writeout(out); printf("BEST %d\n", bestn); }
    else printf("NONE\n");
    return 0;
}
