#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 256
#define PAD 300

static int n = 178;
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

/* delta of flipping j alone */
static inline int delta_one(int j){
  int aj = A[OFF+j];
  const int8_t *p = A + OFF + j;
  int cross = 0, sq = 0;
  for (int k = 1; k < n; k++){
    int s = p[-k] + p[k];
    cross += C[k]*s;
    sq += s*s;
  }
  return -4*aj*cross + 4*sq;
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

static void record(void){
  bestE = Ecur;
  for (int i = 0; i < n; i++) bestA[i] = A[OFF+i];
  save_best();
}

static long ts_run(long maxiter, int tmin, int tmax, long stall, double deadline){
  compute_all();
  if (Ecur < bestE) record();
  for (int j = 0; j < n; j++) tabu[j] = 0;
  long lastimp = 0;
  long iter;
  for (iter = 1; iter <= maxiter; iter++){
    compute_deltas();
    int bj = -1; int bd = 1 << 30; int cnt = 0;
    for (int j = 0; j < n; j++){
      if (tabu[j] > iter && Ecur + delta[j] >= bestE) continue;
      if (delta[j] < bd){ bd = delta[j]; cnt = 1; }
      else if (delta[j] == bd) cnt++;
    }
    if (cnt == 0) bj = rnd(n);
    else {
      int pick = rnd(cnt); bj = -1;
      for (int j = 0; j < n; j++){
        if (tabu[j] > iter && Ecur + delta[j] >= bestE) continue;
        if (delta[j] == bd){ if (pick == 0){ bj = j; break; } pick--; }
      }
      if (bj < 0) bj = rnd(n);
    }
    flip(bj);
    tabu[bj] = (int)(iter + tmin + rnd(tmax - tmin + 1));
    if (Ecur < bestE){ record(); lastimp = iter; }
    if (iter - lastimp > stall) break;
    if ((iter & 255) == 0 && cpu_now() > deadline) break;
  }
  return iter;
}

/* threshold accepting walk */
static long ta_run(long maxmoves, int T0, double alpha, long block, double deadline){
  compute_all();
  if (Ecur < bestE) record();
  double T = (double)T0;
  long t;
  for (t = 1; t <= maxmoves; t++){
    int j = rnd(n);
    int d = delta_one(j);
    if (d <= (int)T) flip(j);
    if (Ecur < bestE) record();
    if ((t % block) == 0){
      T *= alpha;
      if (T < 4.0) T = 4.0;
    }
    if ((t & 1023) == 0 && cpu_now() > deadline) break;
  }
  return t;
}

int main(int argc, char **argv){
  int mode = argc > 1 ? atoi(argv[1]) : 0;
  long seed = argc > 2 ? atol(argv[2]) : 1;
  double tlimit = argc > 3 ? atof(argv[3]) : 10.0;
  int p1 = argc > 4 ? atoi(argv[4]) : 5;     /* ts: tmin | ta: T0 */
  int p2 = argc > 5 ? atoi(argv[5]) : 12;    /* ts: tmax */
  long stall = argc > 6 ? atol(argv[6]) : 20000;
  outfile = argc > 7 ? argv[7] : "best.txt";
  double pmix = argc > 8 ? atof(argv[8]) : 0.3;
  int pstrength = argc > 9 ? atoi(argv[9]) : 8;
  if (argc > 10) n = atoi(argv[10]);
  double alpha = argc > 11 ? atof(argv[11]) : 0.98;
  long block = argc > 12 ? atol(argv[12]) : 500;

  rs = 88172645463325252ULL ^ (uint64_t)(seed*2654435761u + 12345u);
  for (int i = 0; i < 50; i++) xr();

  double t0 = cpu_now();
  double deadline = t0 + tlimit;
  long total = 0; int runs = 0;
  while (cpu_now() < deadline){
    if (bestE == (long long)1<<60 || (double)rnd(1000) < pmix*1000.0) random_seq();
    else perturb_best(1 + rnd(pstrength));
    long it;
    if (mode == 0) it = ts_run(100000000L, p1, p2, stall, deadline);
    else it = ta_run(100000000L, p1, alpha, block, deadline);
    total += it; runs++;
  }
  fprintf(stderr, "done mode=%d runs=%d iters=%ld bestE=%lld score=%lld time=%.1f\n",
          mode, runs, total, bestE, 15842000000LL/bestE, cpu_now()-t0);
  save_best();
  return 0;
}
