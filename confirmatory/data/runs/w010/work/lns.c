#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define CELLS (N*N)
#define MAXPL 60000

static int plcell[MAXPL][7];
static int npl = 0;
static int csr_start[CELLS + 1];
static int *csr_list = NULL;

static int cellPiece[CELLS];
static int piecePl[512];
static int nP = 0;

static int skipped[CELLS];
static int skipList[600];
static int nskip = 0;

static unsigned long long rs = 1234567891234567ULL;
static unsigned rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (unsigned)(rs >> 32); }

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

static inline int fits(int p) {
    for (int k = 0; k < 7; k++) if (cellPiece[plcell[p][k]] >= 0) return 0;
    return 1;
}
static void addPiece(int p) {
    for (int k = 0; k < 7; k++) cellPiece[plcell[p][k]] = nP;
    piecePl[nP++] = p;
}
static void removePieceAt(int i) {
    int p = piecePl[i];
    for (int k = 0; k < 7; k++) cellPiece[plcell[p][k]] = -1;
    int last = piecePl[nP - 1];
    piecePl[i] = last;
    if (i != nP - 1) for (int k = 0; k < 7; k++) cellPiece[plcell[last][k]] = i;
    nP--;
}
static void removeLast(void) { removePieceAt(nP - 1); }

static void refill(int x0, int y0, int w, int h) {
    int guard = 0;
    for (;;) {
        if (++guard > 4000) break;
        int bestc = -1, bestcnt = 1000000;
        for (int y = y0; y < y0 + h; y++) {
            int b = y * N;
            for (int x = x0; x < x0 + w; x++) {
                int c = b + x;
                if (cellPiece[c] >= 0) continue;
                if (skipped[c]) continue;
                int cnt = 0;
                for (int q = csr_start[c]; q < csr_start[c + 1]; q++) if (fits(csr_list[q])) cnt++;
                if (cnt < bestcnt) { bestcnt = cnt; bestc = c; if (cnt == 0) goto out; }
            }
        }
    out:
        if (bestc < 0) break;
        if (bestcnt == 0) { skipped[bestc] = 1; skipList[nskip++] = bestc; continue; }
        int pick = -1, nf = 0;
        for (int q = csr_start[bestc]; q < csr_start[bestc + 1]; q++) {
            int p = csr_list[q];
            if (fits(p)) { nf++; if (rnd() % (unsigned)nf == 0) pick = p; }
        }
        if (pick < 0) { skipped[bestc] = 1; skipList[nskip++] = bestc; continue; }
        addPiece(pick);
    }
    for (int i = 0; i < nskip; i++) skipped[skipList[i]] = 0;
    nskip = 0;
}

static int bestPl[512], bestN = -1;

static void save(void) {
    if (nP > bestN) { bestN = nP; for (int i = 0; i < nP; i++) bestPl[i] = piecePl[i]; }
}
static void writeout(const char *path) {
    FILE *f = fopen(path, "w");
    for (int i = 0; i < bestN; i++) {
        int p = bestPl[i];
        for (int k = 0; k < 7; k++) {
            int c = plcell[p][k];
            fprintf(f, "%d %d%s", c % N, c / N, k == 6 ? "\n" : " ");
        }
    }
    fclose(f);
}

static void load(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) return;
    char line[4096];
    while (fgets(line, sizeof line, f)) {
        int v[14], n = 0;
        char *tok = strtok(line, " \t\n");
        while (tok && n < 14) { v[n++] = atoi(tok); tok = strtok(NULL, " \t\n"); }
        if (n != 14) continue;
        int cells[7];
        for (int i = 0; i < 7; i++) cells[i] = v[2 * i + 1] * N + v[2 * i];
        int c0 = cells[0], pick = -1;
        for (int q = csr_start[c0]; q < csr_start[c0 + 1]; q++) {
            int p = csr_list[q];
            int m = 0;
            for (int k = 0; k < 7; k++) for (int j = 0; j < 7; j++) if (plcell[p][k] == cells[j]) m++;
            if (m == 7) { pick = p; break; }
        }
        if (pick < 0) { fprintf(stderr, "load: piece not found\n"); continue; }
        if (!fits(pick)) { fprintf(stderr, "load: overlap\n"); continue; }
        addPiece(pick);
    }
    fclose(f);
}

int main(int argc, char **argv) {
    double total = argc > 1 ? atof(argv[1]) : 20.0;
    if (argc > 2) rs = (unsigned long long)atoll(argv[2]) * 2862933555777941757ULL + 3037000493ULL;
    const char *in = argc > 3 ? argv[3] : "";
    const char *out = argc > 4 ? argv[4] : "/work/sol_lns.txt";
    clock_t t0 = clock();
    buildplacements();
    buildcsr();
    for (int i = 0; i < CELLS; i++) cellPiece[i] = -1;
    if (in[0]) load(in);
    save();
    fprintf(stderr, "start pieces=%d placements=%d\n", nP, npl);
    long long iters = 0, acc = 0;
    int holeList[CELLS];
    while ((double)(clock() - t0) / CLOCKS_PER_SEC < total) {
        iters++;
        int w = 6 + (int)(rnd() % 7);
        int h = 6 + (int)(rnd() % 7);
        int x0, y0;
        if ((rnd() % 100) < 60) {
            int nh = 0;
            for (int i = 0; i < CELLS; i++) if (cellPiece[i] < 0) holeList[nh++] = i;
            if (nh > 0) {
                int c = holeList[rnd() % (unsigned)nh];
                x0 = (c % N) - (int)(rnd() % (unsigned)w);
                y0 = (c / N) - (int)(rnd() % (unsigned)h);
            } else { x0 = 0; y0 = 0; }
        } else {
            x0 = (int)(rnd() % (unsigned)(N - w + 1));
            y0 = (int)(rnd() % (unsigned)(N - h + 1));
        }
        if (x0 < 0) x0 = 0;
        if (y0 < 0) y0 = 0;
        if (x0 + w > N) x0 = N - w;
        if (y0 + h > N) y0 = N - h;
        int savedN = nP;
        int remPl[400], nrem = 0;
        for (int i = nP - 1; i >= 0; i--) {
            int p = piecePl[i];
            int hit = 0;
            for (int k = 0; k < 7; k++) {
                int c = plcell[p][k], x = c % N, y = c / N;
                if (x >= x0 && x < x0 + w && y >= y0 && y < y0 + h) { hit = 1; break; }
            }
            if (hit) { remPl[nrem++] = p; removePieceAt(i); }
        }
        int afterN = nP;
        refill(x0, y0, w, h);
        if (nP < savedN) {
            while (nP > afterN) removeLast();
            refill(x0, y0, w, h);
            if (nP < savedN) {
                while (nP > afterN) removeLast();
                for (int i = 0; i < nrem; i++) addPiece(remPl[i]);
            } else { acc++; save(); }
        } else { acc++; save(); }
    }
    fprintf(stderr, "iters=%lld accepted=%lld best=%d\n", iters, acc, bestN);
    writeout(out);
    printf("BEST %d\n", bestN);
    return 0;
}
