#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178

static int a[N];
static int C[N];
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

static long long computeE(void){
    long long e = 0;
    for (int k = 1; k < N; k++){
        long long c = 0;
        for (int i = 0; i + k < N; i++) c += a[i]*a[i+k];
        C[k] = (int)c;
        e += c*c;
    }
    return e;
}

static inline int delta(int i){
    const int ai = a[i];
    int d = 0;
    int lim = i < N-1-i ? i : N-1-i;
    int k;
    for (k = 1; k <= lim; k++){
        int s = a[i-k] + a[i+k];
        d += 4*s*s - 4*ai*s*C[k];
    }
    int hi = i < N-1 ? i : N-1;
    for (k = lim+1; k <= hi; k++){
        int s = a[i-k];
        d += 4 - 4*ai*s*C[k];
    }
    int hi2 = N-1-i;
    for (k = lim+1; k <= hi2; k++){
        int s = a[i+k];
        d += 4 - 4*ai*s*C[k];
    }
    return d;
}

static inline void doflip(int i){
    int ai = a[i];
    for (int k = 1; k < N; k++){
        int s = 0;
        if (i-k >= 0) s += a[i-k];
        if (i+k < N) s += a[i+k];
        C[k] -= 2*ai*s;
    }
    a[i] = -ai;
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
    int tmin = argc > 3 ? atoi(argv[3]) : 8;
    int tmax = argc > 4 ? atoi(argv[4]) : 22;
    int stagelimit = argc > 5 ? atoi(argv[5]) : 20000;
    outpath = argc > 6 ? argv[6] : "/work/best.txt";
    const char *startfile = argc > 7 ? argv[7] : "-";
    int pmin = argc > 8 ? atoi(argv[8]) : 2;
    int pmax = argc > 9 ? atoi(argv[9]) : 8;
    int restartmode = argc > 10 ? atoi(argv[10]) : 1;
    int sub = argc > 11 ? atoi(argv[11]) : 0;   /* 0 = full scan, else subset size */

    rngstate = seed*2654435761ULL + 88172645463325252ULL;
    if (!rngstate) rngstate = 1;
    bestE = 1LL<<60;
    for (int i = 0; i < N; i++) besta[i] = 1;
    t0 = now();

    static int tabu[N];
    static int order[N];
    for (int i = 0; i < N; i++) order[i] = i;

    if (strcmp(startfile, "-") != 0) loadstart(startfile);
    else for (int i = 0; i < N; i++) a[i] = (rnd64() & 1) ? 1 : -1;
    E = computeE();
    if (E < bestE){ bestE = E; memcpy(besta, a, sizeof(a)); savebest(); }
    fprintf(stderr, "init E=%lld\n", E);

    long long iters = 0, restarts = 0;
    int tmp[N];

    while (now() - t0 < tlimit){
        restarts++;
        if (restarts > 1){
            int mode = restartmode;
            if (mode == 3) mode = (restarts & 1) ? 1 : 2;
            if (mode == 1){
                memcpy(a, besta, sizeof(a));
                int r = pmin + rndint(pmax - pmin + 1);
                for (int j = 0; j < r; j++){ int p = rndint(N); a[p] = -a[p]; }
            } else if (mode == 2){
                int sh = rndint(N);
                for (int i = 0; i < N; i++) tmp[i] = besta[(i + sh) % N];
                memcpy(a, tmp, sizeof(a));
                int r = pmin + rndint(pmax - pmin + 1);
                for (int j = 0; j < r; j++){ int p = rndint(N); a[p] = -a[p]; }
            } else {
                for (int i = 0; i < N; i++) a[i] = (rnd64() & 1) ? 1 : -1;
            }
            E = computeE();
        }
        for (int i = 0; i < N; i++) tabu[i] = 0;
        long long iter = 0, lastimp = 0;
        while (1){
            iter++; iters++;
            if ((iters & 127) == 0 && now() - t0 >= tlimit) break;
            int bestD = 0x7fffffff, bestI = -1, cnt = 0;
            if (sub <= 0){
                for (int i = 0; i < N; i++){
                    int d = delta(i);
                    if (tabu[i] > iter && E + d >= bestE) continue;
                    if (d < bestD){ bestD = d; bestI = i; cnt = 1; }
                    else if (d == bestD){ cnt++; if (rndint(cnt) == 0) bestI = i; }
                }
            } else {
                for (int t = 0; t < sub; t++){
                    int i = rndint(N);
                    int d = delta(i);
                    if (tabu[i] > iter && E + d >= bestE) continue;
                    if (d < bestD){ bestD = d; bestI = i; }
                }
            }
            if (bestI < 0) break;
            doflip(bestI);
            E += bestD;
            tabu[bestI] = (int)(iter + tmin + rndint(tmax - tmin + 1));
            if (E < bestE){
                bestE = E;
                memcpy(besta, a, sizeof(a));
                savebest();
                lastimp = iter;
                fprintf(stderr, "E=%lld iters=%lld restart=%lld t=%.1f\n", bestE, iters, restarts, now()-t0);
            }
            if (iter - lastimp > stagelimit) break;
        }
    }
    fprintf(stderr, "done bestE=%lld iters=%lld restarts=%lld\n", bestE, iters, restarts);
    savebest();
    printf("%lld %lld\n", bestE, iters);
    return 0;
}
