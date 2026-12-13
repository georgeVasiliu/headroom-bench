#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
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
static inline double rnd01(void){ return (double)(rnd64() >> 11) * (1.0/9007199254740992.0); }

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
    int mode = argc > 3 ? atoi(argv[3]) : 0;      /* 0=LAHC, 1=SA */
    long long L = argc > 4 ? atoll(argv[4]) : 5000;
    double T0 = argc > 5 ? atof(argv[5]) : 300.0;
    double T1 = argc > 6 ? atof(argv[6]) : 1.0;
    outpath = argc > 7 ? argv[7] : "/work/best.txt";
    const char *startfile = argc > 8 ? argv[8] : "-";

    rngstate = seed*2654435761ULL + 88172645463325252ULL;
    if (!rngstate) rngstate = 1;
    bestE = 1LL<<60;
    for (int i = 0; i < N; i++) besta[i] = 1;
    t0 = now();

    if (strcmp(startfile, "-") != 0) loadstart(startfile);
    else for (int i = 0; i < N; i++) a[i] = (rnd64() & 1) ? 1 : -1;
    E = computeE();
    if (E < bestE){ bestE = E; memcpy(besta, a, sizeof(a)); savebest(); }

    long long iters = 0;

    if (mode == 0){
        long long *hist = (long long*)malloc(sizeof(long long)*L);
        for (long long i = 0; i < L; i++) hist[i] = E;
        long long it = 0;
        while (1){
            if ((iters & 1023) == 0 && now() - t0 >= tlimit) break;
            iters++; it++;
            int i = rndint(N);
            int d = delta(i);
            long long cand = E + d;
            long long v = it % L;
            if (cand <= E || cand <= hist[v]){
                doflip(i); E = cand;
                if (E < bestE){ bestE = E; memcpy(besta, a, sizeof(a)); savebest();
                    fprintf(stderr, "E=%lld it=%lld t=%.1f\n", bestE, iters, now()-t0); }
            }
            if (E < hist[v]) hist[v] = E;
        }
    } else {
        double t1 = tlimit;
        while (1){
            if ((iters & 1023) == 0 && now() - t0 >= tlimit) break;
            iters++;
            double frac = (now() - t0) / t1;
            if (frac > 1) frac = 1;
            double T = T0 * pow(T1/T0, frac);
            int i = rndint(N);
            int d = delta(i);
            if (d <= 0 || rnd01() < exp(-(double)d / T)){
                doflip(i); E += d;
                if (E < bestE){ bestE = E; memcpy(besta, a, sizeof(a)); savebest();
                    fprintf(stderr, "E=%lld it=%lld T=%.2f t=%.1f\n", bestE, iters, T, now()-t0); }
            }
        }
    }
    fprintf(stderr, "done mode=%d bestE=%lld iters=%lld\n", mode, bestE, iters);
    savebest();
    printf("%lld %lld\n", bestE, iters);
    return 0;
}
