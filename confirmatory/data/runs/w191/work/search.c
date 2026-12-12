#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>

#define N 178

static signed char a[N];
static int c[N];
static int tabuUntil[N];
static signed char bestA[N];
static long long bestE = (1LL<<60);
static uint32_t rs = 12345u;

static inline uint32_t rnd(void){ rs ^= rs<<13; rs ^= rs>>17; rs ^= rs<<5; return rs; }

static void compute_c(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s += a[i]*a[i+k]; c[k]=s; }
}
static long long energy_of(const signed char *x){
  long long E=0;
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=x[i]*x[i+k]; E += (long long)s*s; }
  return E;
}
static void save_best(void){
  FILE *f = fopen("/work/solution.tmp","w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  rename("/work/solution.tmp","/work/solution.txt");
}

static inline int delta_flip(int i){
  int lo = i < N-1-i ? i : N-1-i;
  int hi = i < N-1-i ? N-1-i : i;
  int S1=0, S2=0;
  for(int k=1;k<=lo;k++){ int s = a[i+k]+a[i-k]; S1 += c[k]*s; S2 += s*s; }
  for(int k=lo+1;k<=hi;k++){
    int s = (i+k<N) ? a[i+k] : a[i-k];
    S1 += c[k]*s; S2 += s*s;
  }
  return -4*(int)a[i]*S1 + 4*S2;
}

static inline void apply_flip(int i){
  int lo = i < N-1-i ? i : N-1-i;
  int hi = i < N-1-i ? N-1-i : i;
  int ai = a[i];
  for(int k=1;k<=lo;k++) c[k] += -2*ai*(a[i+k]+a[i-k]);
  for(int k=lo+1;k<=hi;k++) c[k] += -2*ai*((i+k<N)? a[i+k] : a[i-k]);
  a[i] = -ai;
}

static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 5.0;
  int tl = argc>2? atoi(argv[2]) : 10;
  int th = argc>3? atoi(argv[3]) : 20;
  long long stall = argc>4? atoll(argv[4]) : 20000;
  long long maxIter = argc>5? atoll(argv[5]) : 100000000LL;
  if(argc>6) rs = (uint32_t)atol(argv[6]);
  if(rs==0) rs=1;
  double t0 = cpu_now();
  long long restarts=0, totalIter=0;
  while(cpu_now()-t0 < tlimit){
    for(int i=0;i<N;i++) a[i] = (rnd()&1)? 1 : -1;
    a[0]=1;
    compute_c();
    long long E = energy_of(a);
    if(E < bestE){ bestE=E; memcpy(bestA,a,N); save_best(); }
    memset(tabuUntil,0,sizeof tabuUntil);
    long long lastImp=0;
    for(long long it=0; it<maxIter; it++){
      totalIter++;
      int bd = INT_MAX, bi = -1;
      for(int i=0;i<N;i++){
        int d = delta_flip(i);
        if(tabuUntil[i] > it && E + d >= bestE) continue;
        if(d < bd){ bd = d; bi = i; }
      }
      if(bi<0){ bi = rnd()%N; bd = delta_flip(bi); }
      apply_flip(bi);
      E += bd;
      tabuUntil[bi] = (int)(it + tl + (int)(rnd()%(uint32_t)(th-tl+1)));
      if(E < bestE){ bestE=E; memcpy(bestA,a,N); save_best(); lastImp=it; }
      if(it-lastImp > stall) break;
      if(cpu_now()-t0 >= tlimit) break;
    }
    restarts++;
  }
  fprintf(stderr,"bestE=%lld restarts=%lld iters=%lld time=%.2f\n", bestE, restarts, totalIter, cpu_now()-t0);
  printf("%lld\n", bestE);
  return 0;
}
