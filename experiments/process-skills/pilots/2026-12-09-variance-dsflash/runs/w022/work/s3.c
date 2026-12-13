#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
#define POP 12

static int a[N];
static int C[N];
static long long E;
static unsigned long long rngstate;
static double t0;
static double tlimit;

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

/* population */
static int pop[POP][N];
static long long popE[POP];

static int tabu[N];

/* run tabu search from current a/C/E for 'iters' iterations (or until time limit).
   Returns best energy found; stores best sequence in out. */
static long long tabu_run(int iters, int *out, int tmin, int tmax, long long aspbase){
    long long runBest = E;
    int runBestSeq[N];
    memcpy(runBestSeq, a, sizeof(a));
    for (int i = 0; i < N; i++) tabu[i] = 0;
    for (int iter = 1; iter <= iters; iter++){
        if ((iter & 63) == 0 && now() - t0 >= tlimit) { iters = iter; }
        int bestD = 0x7fffffff, bestI = -1, cnt = 0;
        for (int i = 0; i < N; i++){
            int d = delta(i);
            if (tabu[i] > iter && E + d >= aspbase) continue;
            if (d < bestD){ bestD = d; bestI = i; cnt = 1; }
            else if (d == bestD){ cnt++; if (rndint(cnt) == 0) bestI = i; }
        }
        if (bestI < 0) break;
        doflip(bestI);
        E += bestD;
        tabu[bestI] = iter + tmin + rndint(tmax - tmin + 1);
        if (E < runBest){
            runBest = E;
            memcpy(runBestSeq, a, sizeof(a));
        }
    }
    memcpy(out, runBestSeq, sizeof(a));
    /* restore current state to the best found */
    memcpy(a, runBestSeq, sizeof(a));
    E = computeE();
    return runBest;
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
    unsigned long long seed = argc > 1 ? strtoull(argv[1], 0, 10) : 12345ULL;
    tlimit = argc > 2 ? atof(argv[2]) : 30.0;
    int tmin = argc > 3 ? atoi(argv[3]) : 8;
    int tmax = argc > 4 ? atoi(argv[4]) : 22;
    int tchild = argc > 5 ? atoi(argv[5]) : 1500;
    outpath = argc > 6 ? argv[6] : "/work/best.txt";
    const char *startfile = argc > 7 ? argv[7] : "-";
    int tinit = argc > 8 ? atoi(argv[8]) : 4000;

    rngstate = seed*2654435761ULL + 88172645463325252ULL;
    if (!rngstate) rngstate = 1;
    bestE = 1LL<<60;
    for (int i = 0; i < N; i++) besta[i] = 1;

    t0 = now();
    long long children = 0, tabuits = 0;

    /* init population */
    for (int p = 0; p < POP; p++){
        if (p == 0 && strcmp(startfile, "-") != 0){
            loadstart(startfile);
        } else {
            for (int i = 0; i < N; i++) a[i] = (rnd64() & 1) ? 1 : -1;
        }
        E = computeE();
        int tmp[N];
        long long e = tabu_run(tinit, tmp, tmin, tmax, E - 1);
        tabuits += tinit;
        memcpy(pop[p], tmp, sizeof(tmp));
        popE[p] = e;
        if (e < bestE){ bestE = e; memcpy(besta, tmp, sizeof(tmp)); savebest();
            fprintf(stderr, "init p=%d E=%lld t=%.1f\n", p, bestE, now()-t0); }
    }
    /* sort population ascending by energy (simple) */
    for (int i = 0; i < POP; i++) for (int j = i+1; j < POP; j++)
        if (popE[j] < popE[i]){
            long long te = popE[i]; popE[i] = popE[j]; popE[j] = te;
            int tt[N]; memcpy(tt, pop[i], sizeof(tt)); memcpy(pop[i], pop[j], sizeof(tt)); memcpy(pop[j], tt, sizeof(tt));
        }

    while (now() - t0 < tlimit){
        children++;
        /* tournament selection */
        int p1 = rndint(POP), p2 = rndint(POP);
        int q = rndint(POP); if (popE[q] < popE[p1]) p1 = q;
        q = rndint(POP); if (popE[q] < popE[p2]) p2 = q;
        int child[N];
        if (rnd64() & 1){
            for (int i = 0; i < N; i++) child[i] = (rnd64() & 1) ? pop[p1][i] : pop[p2][i];
        } else {
            /* two-point crossover */
            int x = rndint(N), y = rndint(N);
            if (x > y){ int t = x; x = y; y = t; }
            for (int i = 0; i < N; i++) child[i] = (i >= x && i < y) ? pop[p2][i] : pop[p1][i];
        }
        /* mutation */
        int nm = 1 + (rnd64() % 3 == 0 ? 1 : 0);
        for (int m = 0; m < nm; m++){ int p = rndint(N); child[p] = -child[p]; }

        memcpy(a, child, sizeof(a));
        E = computeE();
        long long asp = bestE - 1;
        if (E < asp) asp = E - 1;
        int cb[N];
        long long ce = tabu_run(tchild, cb, tmin, tmax, asp);
        tabuits += tchild;
        if (ce < bestE){
            bestE = ce; memcpy(besta, cb, sizeof(besta)); savebest();
            fprintf(stderr, "E=%lld children=%lld t=%.1f\n", bestE, children, now()-t0);
        }
        /* replace worst if better */
        int worst = 0;
        for (int i = 1; i < POP; i++) if (popE[i] > popE[worst]) worst = i;
        if (ce < popE[worst]){
            memcpy(pop[worst], cb, sizeof(cb));
            popE[worst] = ce;
        } else if ((rnd64() % 20) == 0){
            /* random immigrant sometimes */
            for (int i = 0; i < N; i++) pop[worst][i] = (rnd64() & 1) ? 1 : -1;
            memcpy(a, pop[worst], sizeof(a));
            popE[worst] = computeE();
        }
    }
    fprintf(stderr, "done bestE=%lld children=%lld tabuits=%lld\n", bestE, children, tabuits);
    savebest();
    printf("%lld\n", bestE);
    return 0;
}
