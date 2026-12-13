#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 177          /* skew-symmetric length */
#define NF 89          /* free variables f[1..89] */
#define OFF 200

static int8_t A[600];
static int C[N+1];
static long long E;
static int f[NF+1];
static int tabu[NF+1];
static int dvals[NF+1];
static int bestf[NF+1];
static long long bestE177 = 1LL<<60;
static int best178[179]; static long long bestE178 = 1LL<<60;
static uint64_t rs = 88172645463325252ULL;
static const char *outfile;
static double t0g;

static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)((xr()>>11)%(uint64_t)m); }
static double cpu_now(void){ struct timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void build(void){
  memset(A,0,sizeof(A));
  for (int i = 1; i <= NF; i++) A[OFF+i] = (int8_t)f[i];
  for (int i = NF+1; i <= N; i++){
    int j = 178 - i;
    int sg = ((179 - i) & 1) ? -1 : 1;
    A[OFF+i] = (int8_t)(sg * f[j]);
  }
}
static void computeC(void){
  E = 0;
  for (int k = 1; k < N; k++){
    int s = 0;
    for (int i = 1; i + k <= N; i++) s += A[OFF+i]*A[OFF+i+k];
    C[k] = s; E += (long long)s*s;
  }
}
static void save178(void){
  FILE *fo = fopen(outfile, "w"); if (!fo) return;
  for (int i = 0; i < 178; i++) fputc(best178[i] > 0 ? '+' : '-', fo);
  fputc('\n', fo); fclose(fo);
}
static void extend_check(void){
  long long Dp = 0, Dm = 0;
  for (int k = 1; k < N; k++){
    Dp += (long long)C[k]*A[OFF+178-k];
    Dm += (long long)C[k]*A[OFF+k];
  }
  long long base = E + 177;
  long long c[4]; c[0] = base + 2*Dp; c[1] = base - 2*Dp; c[2] = base + 2*Dm; c[3] = base - 2*Dm;
  for (int t = 0; t < 4; t++){
    if (c[t] < bestE178){
      bestE178 = c[t];
      int pos = 0;
      if (t >= 2) best178[pos++] = (t == 2) ? 1 : -1;
      for (int i = 1; i <= N; i++) best178[pos++] = A[OFF+i];
      if (t < 2) best178[pos++] = (t == 0) ? 1 : -1;
      save178();
      fprintf(stderr,"E178=%lld score=%lld (E177=%lld) t=%.1f\n", bestE178, 15842000000LL/bestE178, E, cpu_now()-t0g);
    }
  }
}
static inline int move_delta(int i){
  int u = i, v = 178 - i;
  int au = A[OFF+u];
  const int8_t *pu = A + OFF + u;
  int sum = 0;
  if (u == v){
    for (int k = 1; k < N; k++){
      int t = au*(pu[-k] + pu[k]);
      sum += t*(t - C[k]);
    }
  } else {
    int av = A[OFF+v];
    const int8_t *pv = A + OFF + v;
    int k0 = v - u, corr = 2*au*av;
    for (int k = 1; k < N; k++){
      int t = au*(pu[-k] + pu[k]) + av*(pv[-k] + pv[k]);
      if (k == k0) t -= corr;
      sum += t*(t - C[k]);
    }
  }
  return 4*sum;
}
static inline void apply_move(int i){
  int u = i, v = 178 - i;
  int au = A[OFF+u];
  const int8_t *pu = A + OFF + u;
  if (u == v){
    for (int k = 1; k < N; k++){
      int t = au*(pu[-k] + pu[k]);
      C[k] += -2*t;
    }
  } else {
    int av = A[OFF+v];
    const int8_t *pv = A + OFF + v;
    int k0 = v - u, corr = 2*au*av;
    for (int k = 1; k < N; k++){
      int t = au*(pu[-k] + pu[k]) + av*(pv[-k] + pv[k]);
      if (k == k0) t -= corr;
      C[k] += -2*t;
    }
  }
  A[OFF+u] = (int8_t)(-au);
  if (v != u) A[OFF+v] = (int8_t)(-A[OFF+v]);
  f[i] = -f[i];
}
static void random_sk(void){
  for (int i = 1; i <= NF; i++) f[i] = (xr()&1)?1:-1;
  build(); computeC();
}
static void perturb_best(int strength){
  for (int i = 1; i <= NF; i++) f[i] = bestf[i];
  for (int t = 0; t < strength; t++){ int j = 1+rnd(NF); f[j] = -f[j]; }
  build(); computeC();
}
static long ts_run(long maxiter, int tmin, int tmax, long stall, double deadline){
  long runbest = E; long lastimp = 0;
  for (int i = 1; i <= NF; i++) tabu[i] = 0;
  long iter;
  for (iter = 1; iter <= maxiter; iter++){
    int bd = 1<<30, cnt = 0;
    for (int i = 1; i <= NF; i++){
      int d = move_delta(i); dvals[i] = d;
      if (tabu[i] > iter && E + d >= bestE177) continue;
      if (d < bd){ bd = d; cnt = 1; } else if (d == bd) cnt++;
    }
    int bi;
    if (cnt == 0) bi = 1 + rnd(NF);
    else {
      int pick = rnd(cnt); bi = -1;
      for (int i = 1; i <= NF; i++){
        if (tabu[i] > iter && E + dvals[i] >= bestE177) continue;
        if (dvals[i] == bd){ if (pick == 0){ bi = i; break; } pick--; }
      }
      if (bi < 0) bi = 1 + rnd(NF);
    }
    apply_move(bi);
    E += bd;
    tabu[bi] = (int)(iter + tmin + rnd(tmax - tmin + 1));
    extend_check();
    if (E < runbest){ runbest = E; lastimp = iter;
      if (E < bestE177){ bestE177 = E; for (int i = 1; i <= NF; i++) bestf[i] = f[i]; }
    }
    if (iter - lastimp > stall) break;
    if ((iter & 127) == 0 && cpu_now() > deadline) break;
  }
  return iter;
}
static void selftest(void){
  int bad = 0;
  for (int trial = 0; trial < 20; trial++){
    random_sk();
    long long E0 = E;
    for (int t = 0; t < 30; t++){
      int i = 1 + rnd(NF);
      int d = move_delta(i);
      apply_move(i);
      E += d;
      computeC();
      if (E != E0 + d){ /* recompute compare below */ }
      E0 = E;
    }
    /* full check */
    computeC();
    long long Eref = 0;
    for (int k = 1; k < N; k++){ int s = 0; for (int i = 1; i + k <= N; i++) s += A[OFF+i]*A[OFF+i+k]; Eref += (long long)s*s; }
    if (Eref != E) bad++;
    /* skew symmetry check */
    for (int i = 1; i <= N; i++){
      int sg = ((i+1) & 1) ? -1 : 1;
      if (A[OFF+i] != sg * A[OFF+178-i]) bad++;
    }
  }
  fprintf(stderr, "selftest bad=%d\n", bad);
}
int main(int argc, char **argv){
  long seed = argc > 1 ? atol(argv[1]) : 1;
  double tlimit = argc > 2 ? atof(argv[2]) : 10.0;
  outfile = argc > 3 ? argv[3] : "b178.txt";
  double pmix = argc > 4 ? atof(argv[4]) : 0.15;
  int pmax = argc > 5 ? atoi(argv[5]) : 12;
  double stallf = argc > 6 ? atof(argv[6]) : 40.0;
  int tlo = argc > 7 ? atoi(argv[7]) : 5;
  int thi = argc > 8 ? atoi(argv[8]) : 30;
  int dotest = argc > 9 ? atoi(argv[9]) : 0;
  rs = 88172645463325252ULL ^ (uint64_t)(seed*2654435761u + 12345u);
  for (int i = 0; i < 50; i++) xr();
  t0g = cpu_now(); double deadline = t0g + tlimit;
  if (dotest) selftest();
  long total = 0; int runs = 0;
  while (cpu_now() < deadline){
    if (bestE177 == 1LL<<60 || (double)rnd(1000) < pmix*1000.0) random_sk();
    else perturb_best(1 + rnd(pmax));
    int tmin = tlo + rnd(thi - tlo + 1);
    int tmax = tmin + 4 + rnd(15);
    long it = ts_run(100000000L, tmin, tmax, (long)(stallf*NF), deadline);
    total += it; runs++;
  }
  fprintf(stderr,"done runs=%d iters=%ld E177=%lld E178=%lld score=%lld time=%.1f\n",
          runs, total, bestE177, bestE178, 15842000000LL/bestE178, cpu_now()-t0g);
  save178();
  return 0;
}
