#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20

int L[N][N];
int f[N][N];
long long total;
static int cnt[N][N];
static int firstcol[N][N];
static int usedbuf[N * N];

static inline unsigned long long rnd_state;
static inline unsigned long long xrand(void) {
    rnd_state ^= rnd_state << 13; rnd_state ^= rnd_state >> 7; rnd_state ^= rnd_state << 17;
    return rnd_state;
}
static inline int randint(int n) { return (int)(xrand() % (unsigned)n); }
static inline double randd(void) { return (double)(xrand() >> 11) * (1.0 / 9007199254740992.0); }

int compute_f(int r1, int r2) {
    int nu = 0;
    for (int c = 0; c < N; c++) {
        int a = L[r1][c], b = L[r2][c];
        int p = a < b ? a : b, q = a < b ? b : a;
        if (cnt[p][q] == 0) usedbuf[nu++] = p * N + q;
        cnt[p][q]++;
    }
    int s = 0;
    for (int i = 0; i < nu; i++) { int u = usedbuf[i]; int v = cnt[u / N][u % N]; s += v * (v - 1) / 2; cnt[u / N][u % N] = 0; }
    return s;
}

void full_recompute(void) {
    total = 0;
    for (int r1 = 0; r1 < N; r1++) for (int r2 = r1 + 1; r2 < N; r2++) { int v = compute_f(r1, r2); f[r1][r2] = v; total += v; }
}

// collect intercalates of row pair into out[] pairs (c1,c2) ; returns count
int collect(int r1, int r2, int *c1s, int *c2s) {
    int nu = 0;
    for (int c = 0; c < N; c++) {
        int a = L[r1][c], b = L[r2][c];
        int p = a < b ? a : b, q = a < b ? b : a;
        if (cnt[p][q] == 0) { usedbuf[nu++] = p * N + q; firstcol[p][q] = c; }
        cnt[p][q]++;
    }
    int nc = 0;
    for (int c = 0; c < N; c++) {
        int a = L[r1][c], b = L[r2][c];
        int p = a < b ? a : b, q = a < b ? b : a;
        if (cnt[p][q] == 2 && firstcol[p][q] != c) { c1s[nc] = firstcol[p][q]; c2s[nc] = c; nc++; }
    }
    for (int i = 0; i < nu; i++) { int u = usedbuf[i]; cnt[u / N][u % N] = 0; }
    return nc;
}

void readfile(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) { fprintf(stderr, "cannot open %s\n", path); exit(1); }
    for (int r = 0; r < N; r++) for (int c = 0; c < N; c++) if (fscanf(fp, "%d", &L[r][c]) != 1) { fprintf(stderr, "read err\n"); exit(1); }
    fclose(fp);
}
void writefile(const char *path) {
    FILE *fp = fopen(path, "w");
    for (int r = 0; r < N; r++) { for (int c = 0; c < N; c++) fprintf(fp, c ? " %d" : "%d", L[r][c]); fprintf(fp, "\n"); }
    fclose(fp);
}
int check_latin(void) {
    for (int r = 0; r < N; r++) { int s[N] = {0}; for (int c = 0; c < N; c++) { if (L[r][c] < 0 || L[r][c] >= N || s[L[r][c]]++) return 0; } }
    for (int c = 0; c < N; c++) { int s[N] = {0}; for (int r = 0; r < N; r++) { if (s[L[r][c]]++) return 0; } }
    return 1;
}

// apply intercalate switch on rows r1,r2 cols c1,c2
static inline void apply_switch(int r1, int r2, int c1, int c2) {
    int t = L[r1][c1]; L[r1][c1] = L[r1][c2]; L[r1][c2] = t;
    t = L[r2][c1]; L[r2][c1] = L[r2][c2]; L[r2][c2] = t;
}

// recompute affected f-values for rows r1,r2 ; returns new total contribution
static inline long long recompute_rows(int r1, int r2, int *which, int nw) {
    long long sum = 0;
    for (int i = 0; i < nw; i++) {
        int r = which[i];
        for (int s = 0; s < N; s++) {
            if (s == r) continue;
            int a = r < s ? r : s, b = r < s ? s : r;
            if (a == r1 || a == r2 || b == r1 || b == r2) continue;
            sum += f[a][b];
        }
    }
    return sum;
}

int main(int argc, char **argv) {
    // usage: search <inputfile> <outfile> <iters> <seed> <T0> <T1> <mode>
    const char *inp = argv[1], *outp = argv[2];
    long iters = atol(argv[3]);
    rnd_state = strtoull(argv[4], 0, 10) * 2654435761ULL + 12345;
    double T0 = atof(argv[5]), T1 = atof(argv[6]);
    int mode = argc > 7 ? atoi(argv[7]) : 0;
    readfile(inp);
    if (!check_latin()) { fprintf(stderr, "input not latin\n"); return 1; }
    full_recompute();
    long long best = total;
    int bestL[N][N];
    memcpy(bestL, L, sizeof(L));
    fprintf(stderr, "start total=%lld\n", total);
    double logr = (T1 > 0 && T0 > 0) ? log(T1 / T0) : 0;
    int c1s[512], c2s[512];
    long long accepted = 0, improved = 0;
    for (long it = 0; it < iters; it++) {
        double T = T0 * exp(logr * (double)it / (double)iters);
        if (T < 1e-9) T = 1e-9;
        int r1 = randint(N), r2 = randint(N);
        if (r1 == r2) continue;
        if (r1 > r2) { int t = r1; r1 = r2; r2 = t; }
        int nc = collect(r1, r2, c1s, c2s);
        if (nc == 0) continue;
        int k = randint(nc);
        int c1 = c1s[k], c2 = c2s[k];
        long long oldsum = f[r1][r2];
        for (int s = 0; s < N; s++) { if (s != r1) { int a = r1 < s ? r1 : s, b = r1 < s ? s : r1; oldsum += f[a][b]; } if (s != r2) { int a = r2 < s ? r2 : s, b = r2 < s ? s : r2; oldsum += f[a][b]; } }
        // careful double counting f[r1][r2]
        apply_switch(r1, r2, c1, c2);
        // recompute f for all pairs involving r1 or r2
        long long newsum = 0;
        for (int s = 0; s < N; s++) {
            if (s == r1) continue;
            int a = r1 < s ? r1 : s, b = r1 < s ? s : r1;
            int v = compute_f(a, b); f[a][b] = v; newsum += v;
        }
        for (int s = 0; s < N; s++) {
            if (s == r2 || s == r1) continue;
            int a = r2 < s ? r2 : s, b = r2 < s ? s : r2;
            int v = compute_f(a, b); f[a][b] = v; newsum += v;
        }
        int v = compute_f(r1, r2); f[r1][r2] = v; newsum += v;
        long long delta = newsum - oldsum;
        int accept = delta > 0;
        if (!accept) { if (randd() < exp((double)delta / T)) accept = 1; }
        if (accept) { total += delta; accepted++; }
        else { apply_switch(r1, r2, c1, c2); /* revert */
            for (int s = 0; s < N; s++) { if (s == r1) continue; int a = r1 < s ? r1 : s, b = r1 < s ? s : r1; f[a][b] = compute_f(a, b); }
            for (int s = 0; s < N; s++) { if (s == r2 || s == r1) continue; int a = r2 < s ? r2 : s, b = r2 < s ? s : r2; f[a][b] = compute_f(a, b); }
            f[r1][r2] = compute_f(r1, r2);
        }
        if (total > best) { best = total; memcpy(bestL, L, sizeof(L)); improved++;
            writefile(outp);
            fprintf(stderr, "it=%ld best=%lld T=%.3f\n", it, best, T);
        }
        if ((it & 0xFFFFF) == 0 && it > 0) fprintf(stderr, "it=%ld total=%lld best=%lld T=%.3f acc=%lld\n", it, total, best, T, accepted);
    }
    memcpy(L, bestL, sizeof(L));
    writefile(outp);
    fprintf(stderr, "FINAL best=%lld\n", best);
    return 0;
}
