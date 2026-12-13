#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 256
#define PAD 128

static int n = 178;
static void setn(int v){ n = v; }
static int OFF = PAD;
static int8_t A[PAD + MAXN + PAD];
static int C[MAXN];
static long long Ecur;
static int8_t bestA[MAXN];
static long long bestE = (long long)1 << 60;
static int delta[MAXN];
static int tabu[MAXN];
static uint64_t rs = 88172645463325252ULL;
static const char *outfile;

static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)((xr()>>11)%(uint64_t)m); }

static double cpu_now(void){
  struct timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static void compute_all(void){
  Ecur = 0;
  for (int k = 1; k < n; k++){
    int s = 0;
    for (int i = 0; i < n - k; i++) s += A[OFF+i]*A[OFF+i+k];
    C[k] = s; Ecur += (long long)s*s;
  }
}

static void save_best(void){
  FILE *f = fopen(outfile, "w");
  if (!f) return;
  for (int i = 0; i < n; i++) fputc(bestA[i] > 0 ? '+' : '-', f);
  fputc('\n', f);
  fclose(f);
}

static inline void compute_deltas(void){
  for (int j = 0; j < n; j++){
    int aj = A[OFF+j];
    int cross = 0, sq = 0;
    const int8_t *p = A + OFF + j;
    for (int k = 1; k < n; k++){
      int s = p[-k] + p[k];
      cross += C[k]*s;
      sq += s*s;
    }
    delta[j] = -4*aj*cross + 4*sq;
  }
}

static inline void flip(int j){
  int aj = A[OFF+j];
  const int8_t *p = A + OFF + j;
  long long dE = 0;
  for (int k = 1; k < n; k++){
    int s = p[-k] + p[k];
    int d = -2*aj*s;
    dE += 2*(long long)C[k]*d + (long long)d*d;
    C[k] += d;
  }
  Ecur += dE;
  A[OFF+j] = (int8_t)(-aj);
}

static void random_seq(void){
  memset(A, 0, sizeof(A));
  for (int i = 0; i < n; i++) A[OFF+i] = (xr() & 1) ? 1 : -1;
}

static void perturb_best(int strength){
  memset(A, 0, sizeof(A));
  for (int i = 0; i < n; i++) A[OFF+i] = bestA[i];
  for (int t = 0; t < strength; t++){
    int j = rnd(n);
    A[OFF+j] = (int8_t)(-A[OFF+j]);
  }
}

/* one tabu-search run; returns iterations done */
static long ts_run(long maxiter, int tmin, int tmax, long stall, double deadline){
  compute_all();
  for (int j = 0; j < n; j++) tabu[j] = 0;
  long lastimp = 0;
  long iter;
  for (iter = 1; iter <= maxiter; iter++){
    compute_deltas();
    int bj = -1; int bd = 1 << 30;
    for (int j = 0; j < n; j++){
      if (tabu[j] > iter && Ecur + delta[j] >= bestE) continue;
      if (delta[j] < bd){ bd = delta[j]; bj = j; }
    }
    if (bj < 0){ /* everything tabu: pick random */
      bj = rnd(n);
    }
    flip(bj);
    tabu[bj] = (int)(iter + tmin + rnd(tmax - tmin + 1));
    if (Ecur < bestE){
      bestE = Ecur;
      for (int i = 0; i < n; i++) bestA[i] = A[OFF+i];
      save_best();
      lastimp = iter;
      fprintf(stderr, "E=%lld F=%.4f iter=%ld t=%.1f\n", bestE,
              15842000000.0/(double)bestE, iter, cpu_now());
    }
    if (iter - lastimp > stall) break;
    if ((iter & 1023) == 0 && cpu_now() > deadline) break;
  }
  return iter;
}

int main(int argc, char **argv){
  long seed = argc > 1 ? atol(argv[1]) : 1;
  double tlimit = argc > 2 ? atof(argv[2]) : 10.0;
  int tmin = argc > 3 ? atoi(argv[3]) : 5;
  int tmax = argc > 4 ? atoi(argv[4]) : 12;
  long stall = argc > 5 ? atol(argv[5]) : 20000;
  outfile = argc > 6 ? argv[6] : "best.txt";
  double pmix = argc > 7 ? atof(argv[7]) : 0.3;
  int pstrength = argc > 8 ? atoi(argv[8]) : 8;

  if (argc > 9) n = atoi(argv[9]);
  rs = 88172645463325252ULL ^ (uint64_t)(seed*2654435761u + 12345u);
  for (int i = 0; i < 50; i++) xr();

  double t0 = cpu_now();
  double deadline = t0 + tlimit;
  long total = 0; int runs = 0;
  while (cpu_now() < deadline){
    if (bestE == (long long)1<<60 || (double)rnd(1000) < pmix*1000.0) random_seq();
    else perturb_best(1 + rnd(pstrength));
    long it = ts_run(100000000L, tmin, tmax, stall, deadline);
    total += it; runs++;
  }
  fprintf(stderr, "done runs=%d iters=%ld bestE=%lld score=%lld time=%.1f\n",
          runs, total, bestE, 15842000000LL/bestE, cpu_now()-t0);
  save_best();
  return 0;
}
