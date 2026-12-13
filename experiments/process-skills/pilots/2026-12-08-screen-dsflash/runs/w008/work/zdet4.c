#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#define N 23
#define MAXL 400000
typedef double ld;

static int M[N][N];
static ld inv[N][N];
static ld detv;
static int bestM[N][N];
static __int128 bestdet = -1;
static char *outpath = "/work/best.txt";
static double bestf = 0.0;

static uint64_t S0, S1, S2, S3;
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t nxt(void) {
    const uint64_t result = rotl(S1 * 5, 7) * 9;
    const uint64_t t = S1 << 17;
    S2 ^= S0; S3 ^= S1; S1 ^= S2; S0 ^= S3; S2 ^= t; S3 = rotl(S3, 45);
    return result;
}
static void seedrng(uint64_t s) {
    for (int i = 0; i < 4; i++) {
        s += 0x9e3779b97f4a7c15ULL;
        uint64_t z = s;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        z ^= z >> 31;
        switch (i) { case 0: S0 = z; break; case 1: S1 = z; break; case 2: S2 = z; break; case 3: S3 = z; break; }
    }
}

static __int128 exact_det(void) {
    static __int128 A[N][N];
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) A[i][j] = M[i][j];
    int sign = 1;
    __int128 prev = 1;
    for (int k = 0; k < N - 1; k++) {
        if (A[k][k] == 0) {
            int piv = -1;
            for (int i = k + 1; i < N; i++) if (A[i][k] != 0) { piv = i; break; }
            if (piv < 0) return 0;
            for (int j = 0; j < N; j++) { __int128 t = A[k][j]; A[k][j] = A[piv][j]; A[piv][j] = t; }
            sign = -sign;
        }
        for (int i = k + 1; i < N; i++) {
            __int128 aik = A[i][k], akk = A[k][k];
            for (int j = k + 1; j < N; j++)
                A[i][j] = (A[i][j] * akk - aik * A[k][j]) / prev;
        }
        prev = A[k][k];
        if (prev == 0) return 0;
    }
    __int128 r = sign * A[N - 1][N - 1];
    return r < 0 ? -r : r;
}

static void print128(char *buf, __int128 v) {
    if (v == 0) { strcpy(buf, "0"); return; }
    char tmp[64]; int n = 0;
    while (v > 0) { tmp[n++] = '0' + (int)(v % 10); v /= 10; }
    for (int i = 0; i < n; i++) buf[i] = tmp[n - 1 - i];
    buf[n] = 0;
}

static void save_best(void) {
    FILE *f = fopen(outpath, "w");
    if (!f) return;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) fprintf(f, "%s%d", j ? " " : "", M[i][j]);
        fprintf(f, "\n");
    }
    fclose(f);
}

static int invmat(void) {
    static ld a[N][N], b[N][N];
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) { a[i][j] = (ld)M[i][j]; b[i][j] = (i == j) ? 1.0 : 0.0; }
    ld det = 1.0;
    for (int k = 0; k < N; k++) {
        int piv = k; ld mx = fabs(a[k][k]);
        for (int i = k + 1; i < N; i++) if (fabs(a[i][k]) > mx) { mx = fabs(a[i][k]); piv = i; }
        if (mx < 1e-20) return 0;
        if (piv != k) {
            for (int j = 0; j < N; j++) { ld t = a[k][j]; a[k][j] = a[piv][j]; a[piv][j] = t; t = b[k][j]; b[k][j] = b[piv][j]; b[piv][j] = t; }
            det = -det;
        }
        ld p = a[k][k]; det *= p; ld pinv = 1.0 / p;
        for (int j = 0; j < N; j++) { a[k][j] *= pinv; b[k][j] *= pinv; }
        for (int i = 0; i < N; i++) {
            if (i == k) continue;
            ld f = a[i][k];
            if (f != 0) { for (int j = 0; j < N; j++) { a[i][j] -= f * a[k][j]; b[i][j] -= f * b[k][j]; } }
        }
    }
    memcpy(inv, b, sizeof(b));
    detv = det;
    return 1;
}

static inline void dash_update(int i, int j) {
    ld d = -2.0 * (ld)M[i][j];
    ld denom = 1.0 + d * inv[j][i];
    ld coli[N], rowj[N];
    for (int a = 0; a < N; a++) coli[a] = inv[a][i];
    for (int b = 0; b < N; b++) rowj[b] = inv[j][b];
    ld f = d / denom;
    for (int a = 0; a < N; a++) {
        ld ca = coli[a] * f;
        ld *row = inv[a];
        for (int b = 0; b < N; b++) row[b] -= ca * rowj[b];
    }
    detv *= denom;
    M[i][j] = -M[i][j];
}

static double elapsed(clock_t t0) { return (double)(clock() - t0) / CLOCKS_PER_SEC; }

/* check current matrix exactly; save if improved. Returns 1 if improved */
static int check_save(void) {
    ld ad = fabs(detv);
    if (ad > bestf * (1.0 + 1e-13)) {
        __int128 e = exact_det();
        if (e > bestdet) {
            bestdet = e; memcpy(bestM, M, sizeof(M));
            save_best();
            char buf[64]; print128(buf, bestdet);
            fprintf(stderr, "improved %s (cpu %.1f)\n", buf, elapsed(0));
            fflush(stderr);
            if (ad > bestf) bestf = ad;
            return 1;
        }
        if (ad > bestf) bestf = ad;
    }
    return 0;
}

static void greedy(void) {
    int since = 0;
    for (;;) {
        ld bestr = -1.0; int bi = -1, bj = -1;
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                if (i == j) continue;
                ld r = 1.0 - 2.0 * (ld)M[i][j] * inv[j][i];
                ld ar = fabs(r);
                if (ar > bestr) { bestr = ar; bi = i; bj = j; }
            }
        }
        if (bestr > 1.0 + 1e-12) {
            dash_update(bi, bj);
            if (++since >= 500) { if (!invmat()) return; since = 0; }
        } else return;
    }
}

static void polish_and_check(void) {
    static int saveM[N][N]; static ld saveInv[N][N]; static ld saveDet;
    memcpy(saveM, M, sizeof(M)); memcpy(saveInv, inv, sizeof(inv)); saveDet = detv;
    greedy();
    check_save();
    memcpy(M, saveM, sizeof(M)); memcpy(inv, saveInv, sizeof(inv)); detv = saveDet;
}

static void loadmat(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) return;
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++)
        if (fscanf(f, "%d", &M[i][j]) != 1) { fclose(f); return; }
    fclose(f);
    memcpy(bestM, M, sizeof(M));
}

int main(int argc, char **argv) {
    double tlimit = (argc > 1) ? atof(argv[1]) : 30.0;
    uint64_t sd = (argc > 2) ? strtoull(argv[2], 0, 10) : 1;
    long L = (argc > 3) ? atol(argv[3]) : 30000;
    if (L < 1) L = 1; if (L > MAXL) L = MAXL;
    if (argc > 6) outpath = argv[6];
    seedrng(sd);
    clock_t t0 = clock();
    static double hist[MAXL];

    /* starting matrix: random */
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) M[i][j] = (i == j) ? 0 : ((nxt() & 1) ? 1 : -1);
    if (argc > 4) { loadmat(argv[4]); __int128 e0 = exact_det(); bestdet = e0; bestf = (double)e0;
        char buf[64]; print128(buf, bestdet); fprintf(stderr, "loaded %s\n", buf); }
    if (!invmat()) return 0;
    /* establish initial best: greedy + exact */
    greedy();
    if (!invmat()) return 0;
    { __int128 e = exact_det(); if (e > bestdet) { bestdet = e; memcpy(bestM, M, sizeof(M)); save_best(); bestf = (double)e;
        char buf[64]; print128(buf, bestdet); fprintf(stderr, "init %s\n", buf); } }
    memcpy(M, bestM, sizeof(M));
    if (!invmat()) return 0;

    double cur = fabs(detv);
    for (long i = 0; i < L; i++) hist[i] = cur;
    long idx = 0, acc = 0, steps = 0;

    long tick = 0;
    while (++tick % 4096 || elapsed(t0) < tlimit) {
        int i = (int)(nxt() % N), j = (int)(nxt() % N);
        if (i == j) { steps++; continue; }
        steps++;
        ld r = 1.0 - 2.0 * (ld)M[i][j] * inv[j][i];
        double curdet = fabs(detv);
        double newv = curdet * fabs((double)r);
        if (newv >= hist[idx] || newv >= curdet) {
            dash_update(i, j);
            if (++acc % 1000 == 0) {
                if (!invmat()) break;
                if (fabs(detv) > bestf * (1.0 + 1e-13)) polish_and_check();
            }
        }
        hist[idx] = fabs(detv);
        if (++idx >= L) idx = 0;
        if ((steps & 0x3FFFFF) == 0) {  /* ~4M steps: stagnation restart from best */
            if (elapsed(t0) > tlimit) break;
            memcpy(M, bestM, sizeof(M));
            int p = 1 + (int)(nxt() % 4);
            for (int t = 0; t < p; t++) { int a = (int)(nxt() % N), b = (int)(nxt() % N); if (a != b) M[a][b] = -M[a][b]; else t--; }
            if (!invmat()) break;
            double d0 = fabs(detv);
            for (long q = 0; q < L; q++) hist[q] = d0;
        }
    }
    /* final polish */
    if (invmat()) { greedy(); check_save(); }
    fprintf(stderr, "done acc=%ld steps=%ld\n", acc, steps);
    return 0;
}
