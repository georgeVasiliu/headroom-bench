#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178

static int a[N];
static int C[N];
static signed char T[N][N];   /* T[i][k] = a[i-k]+a[i+k], k=1..N-1 */
static long long E;
static unsigned long long rngstate;
static double t0, tlimit;

static inline unsigned long long rnd64(void){
    rngstate ^= rngstate << 13;
    rngstate ^= rngstate >> 7;
    rngstate ^= rngstate << 17;
    return rngstate;
}
static inline int rndint(int n){ return (int)(rnd64() % (unsigned long long)n); }

static void rebuildT(void){
    for (int i = 0; i < N; i++){
        signed char *Ti = T[i];
        for (int k = 1; k < N; k++){
            int s = 0;
            if (i-k >= 0) s += a[i-k];
            if (i+k < N) s += a[i+k];
            Ti[k] = (signed char)s;
        }
    }
}

static long long computeE(void){
    long long e = 0;
    for (int k = 1; k < N; k++){
        long long c = 0;
        for (int i = 0; i + k < N; i++) c += a[i]*a[i+k];
        C[k] = (int)c;
        e += c*c;
    }
    rebuildT();
    return e;
}

static inline int singleDelta(int i){
    const int u = -2*a[i];
    const signed char *Ti = T[i];
    int d = 0;
    for (int k = 1; k < N; k++){
        int D = u*Ti[k];
        d += D*D + 2*C[k]*D;
    }
    return d;
}

static inline int pairDelta(int i, int j){
    const int u = -2*a[i], v = -2*a[j];
    const int cr = 4*a[i]*a[j];
    const int dij = j - i;
    const signed char *Ti = T[i], *Tj = T[j];
    int d = 0;
    for (int k = 1; k < N; k++){
        int D = u*Ti[k] + v*Tj[k];
        if (k == dij) D += cr;
        d += D*D + 2*C[k]*D;
    }
    return d;
}

static inline void doflip1(int i){
    int ai = a[i];
    for (int k = 1; k < N; k++) C[k] -= 2*ai*T[i][k];
    a[i] = -ai;
    rebuildT();
}

static long long bestE;
static int besta[N];
static const char *outpath;
static double now(void){
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9*ts.tv_nsec;
}
static void savebest(void){
    FILE *f = fopen(outpath, "w");
    if (!f) return;
    for (int i = 0; i < N; i++) fputc(besta[i] > 0 ? '+' : '-', f);
    fputc('\n', f);
    fclose(f);
}
static void loadstart(const char *path){
    FILE *f = fopen(path, "r");
    if (!f) return;
    int i = 0, c;
    while ((c = fgetc(f)) != EOF && i < N){
        if (c == '+') a[i++] = 1;
        else if (c == '-') a[i++] = -1;
    }
    fclose(f);
}

int main(int argc, char **argv){
    unsigned long long seed = argc > 1 ? strtoull(argv[1], 0, 10) : 1;
    tlimit = argc > 2 ? atof(argv[2]) : 30.0;
    int W = argc > 3 ? atoi(argv[3]) : 10;
    outpath = argc > 4 ? argv[4] : "/work/best.txt";
    const char *startfile = argc > 5 ? argv[5] : "-";
    int pmin = argc > 6 ? atoi(argv[6]) : 3;
    int pmax = argc > 7 ? atoi(argv[7]) : 12;
    int validate = argc > 8 ? atoi(argv[8]) : 0;

    rngstate = seed*2654435761ULL + 88172645463325252ULL;
    if (!rngstate) rngstate = 1;
    t0 = now();

    if (strcmp(startfile, "-") != 0) loadstart(startfile);
    else for (int i = 0; i < N; i++) a[i] = (rnd64() & 1) ? 1 : -1;
    E = computeE();

    if (validate){
        for (int t = 0; t < 3000; t++){
            int i = rndint(N), j = rndint(N);
            int d;
            if (i == j) d = singleDelta(i);
            else { if (i > j){ int q = i; i = j; j = q; } d = pairDelta(i, j); }
            if (i == j) doflip1(i); else { doflip1(i); doflip1(j); }
            E += d;
            long long e2 = computeE();
            if (e2 != E){ printf("MISMATCH t=%d %lld %lld\n", t, E, e2); return 1; }
            E = e2;
        }
        printf("VALID OK E=%lld\n", E);
        return 0;
    }

    bestE = E;
    memcpy(besta, a, sizeof(a));
    savebest();
    fprintf(stderr, "init E=%lld\n", E);

    long long iters = 0, restarts = 0;
    int cur[N];

    while (now() - t0 < tlimit){
        restarts++;
        if (restarts > 1){
            memcpy(a, besta, sizeof(a));
            int r = pmin + rndint(pmax - pmin + 1);
            for (int j = 0; j < r; j++){ int p = rndint(N); a[p] = -a[p]; }
            E = computeE();
        }
        /* VND: steepest descent over singles and window pairs */
        while (1){
            if (now() - t0 >= tlimit) break;
            int bd = 0, bi = -1, bj = -1;
            for (int i = 0; i < N; i++){
                int d = singleDelta(i);
                if (d < bd){ bd = d; bi = i; bj = -1; }
            }
            if (bi < 0){
                for (int i = 0; i < N; i++){
                    int jmax = i + W; if (jmax > N-1) jmax = N-1;
                    for (int j = i+1; j <= jmax; j++){
                        int d = pairDelta(i, j);
                        if (d < bd){ bd = d; bi = i; bj = j; }
                    }
                }
            }
            if (bi < 0) break;   /* local optimum */
            iters++;
            if (bj < 0) doflip1(bi);
            else { doflip1(bi); doflip1(bj); }
            E += bd;
            if (E < bestE){
                bestE = E;
                memcpy(besta, a, sizeof(a));
                savebest();
                fprintf(stderr, "E=%lld iters=%lld restart=%lld t=%.1f\n", bestE, iters, restarts, now()-t0);
            }
        }
    }
    fprintf(stderr, "done bestE=%lld iters=%lld restarts=%lld\n", bestE, iters, restarts);
    savebest();
    printf("%lld %lld %lld\n", bestE, iters, restarts);
    return 0;
}
