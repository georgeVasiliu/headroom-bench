// LABS search for n=178 : tabu search with restarts / ILS
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 178
#define OFF 512
#define ASZ (3*N+1024)

static int8_t A[ASZ];
static int C[N];
static int8_t bestSeq[N+1];
static int bestE = 1 << 30;

static inline int energyOf(void){
    int e = 0;
    for (int k = 1; k < N; k++) e += C[k]*C[k];
    return e;
}

static void recomputeC(void){
    for (int k = 1; k < N; k++){
        int s = 0;
        const int8_t *p = A + OFF;
        for (int i = 1; i + k <= N; i++) s += (int)p[i]*(int)p[i+k];
        C[k] = s;
    }
}

static inline void doFlip(int j){
    int aj = A[OFF+j];
    const int8_t *base = A + OFF + j;
    for (int k = 1; k < N; k++){
        C[k] += -2*aj*((int)base[k] + (int)base[-k]);
    }
    A[OFF+j] = (int8_t)(-aj);
}

// compute deltas for all j exploiting deltaE(j) and deltaE(N+1-j) share P,Q
static inline void allDeltas(int *del){
    int half = N/2; // 89
    for (int j = 1; j <= half; j++){
        const int8_t *base = A + OFF + j;
        int P = 0, Q = 0;
        for (int k = 1; k < N; k++){
            int t = (int)base[k] + (int)base[-k];
            P += C[k]*t;
            Q += t*t;
        }
        int q4 = 4*Q;
        del[j] = -4*(int)A[OFF+j]*P + q4;
        del[N+1-j] = -4*(int)A[OFF+N+1-j]*P + q4;
    }
}

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs;
}

static void saveBest(const char *fn){
    FILE *f = fopen(fn, "w");
    if (!f) return;
    for (int i = 1; i <= N; i++) fputc(bestSeq[i] > 0 ? '+' : '-', f);
    fputc('\n', f);
    fclose(f);
}

static int deltas[N+1];
static int tabu[N+1];

// one tabu run starting from current A (already loaded); returns best E found in run
static int tabuRun(long long maxNoImp, int tmin, int tmax, long long itersLimit, clock_t t0, double tl){
    recomputeC();
    int E = energyOf();
    int iter = 0; long long lastImp = 0;
    for (int j = 0; j <= N; j++) tabu[j] = 0;
    while (1){
        if ((iter & 255) == 0){
            if ((double)(clock()-t0)/CLOCKS_PER_SEC > tl) return E;
        }
        allDeltas(deltas);
        int bestd = 1 << 30, bj = -1;
        for (int j = 1; j <= N; j++){
            int d = deltas[j];
            if (tabu[j] > iter && E + d >= bestE) continue;
            if (d < bestd){ bestd = d; bj = j; }
        }
        if (bj < 0){ // all tabu (shouldn't happen with aspiration) : pick least tabu
            bj = 1 + (int)(rnd() % N);
            bestd = deltas[bj];
        }
        doFlip(bj);
        E += bestd;
        iter++;
        tabu[bj] = iter + tmin + (int)(rnd() % (unsigned)(tmax - tmin + 1));
        if (E < bestE){
            bestE = E;
            memcpy(bestSeq, A + OFF, N+1);
            saveBest("/work/best_seq.txt");
            lastImp = iter;
        }
        if (iter - lastImp > maxNoImp) return E;
    }
}

int main(int argc, char **argv){
    double tl = (argc > 1) ? atof(argv[1]) : 10.0;
    rs = (argc > 2) ? strtoull(argv[2], 0, 10) : 12345;
    rs = rs*6364136223846793005ULL + 1442695040888963407ULL;
    if (rs == 0) rs = 7;
    int tmin = (argc > 3) ? atoi(argv[3]) : 6;
    int tmax = (argc > 4) ? atoi(argv[4]) : 25;
    long long maxNoImp = (argc > 5) ? atoll(argv[5]) : 30000;
    memset(A, 0, sizeof(A));
    clock_t t0 = clock();
    long long restarts = 0;
    while ((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
        for (int i = 1; i <= N; i++) A[OFF+i] = (rnd() & 1) ? 1 : -1;
        tabuRun(maxNoImp, tmin, tmax, 0, t0, tl);
        restarts++;
    }
    printf("best E=%d restarts=%lld\n", bestE, restarts);
    return 0;
}
