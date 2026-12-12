#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>

#define N 178

static int16_t a16[N], ar[N], c16[N];
static signed char a8[N];
static int tabuUntil[N];
static signed char bestA[N];
static long long bestE = (1LL<<60);
static uint32_t rs = 12345u;

static inline uint32_t rnd(void){ rs ^= rs<<13; rs ^= rs>>17; rs ^= rs<<5; return rs; }

static void sync_rev(void){ for(int i=0;i<N;i++){ a16[i]=a8[i]; ar[N-1-i]=a8[i]; } }
static void compute_c(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s += a8[i]*a8[i+k]; c16[k]=(int16_t)s; }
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
  const int16_t *p1 = a16 + i + 1;
  const int16_t *p2 = ar + (N-1-i) + 1;
  const int16_t *cc = c16 + 1;
  int S1=0, U=0;
  for(int k=0;k<lo;k++){ int s = p1[k]+p2[k]; S1 += cc[k]*s; U += p1[k]*p2[k]; }
  if(i < N-1-i) { for(int k=lo;k<hi;k++) S1 += cc[k]*p1[k]; }
  else          { for(int k=lo;k<hi;k++) S1 += cc[k]*p2[k]; }
  return -4*(int)a16[i]*S1 + 4*((N-1) + 2*U);
}

static inline void apply_flip(int i){
  int lo = i < N-1-i ? i : N-1-i;
  int hi = i < N-1-i ? N-1-i : i;
  int ai = a8[i];
  const int16_t *p1 = a16 + i + 1;
  const int16_t *p2 = ar + (N-1-i) + 1;
  if(i < N-1-i){ for(int k=0;k<lo;k++) c16[k+1] += -2*ai*(p1[k]+p2[k]);
                 for(int k=lo;k<hi;k++) c16[k+1] += -2*ai*p1[k]; }
  else         { for(int k=0;k<lo;k++) c16[k+1] += -2*ai*(p1[k]+p2[k]);
                 for(int k=lo;k<hi;k++) c16[k+1] += -2*ai*p2[k]; }
  a8[i] = -ai;
  a16[i] = -ai;
  ar[N-1-i] = -ai;
}

static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 5.0;
  int tl = argc>2? atoi(argv[2]) : 5;
  int th = argc>3? atoi(argv[3]) : 10;
  long long stall = argc>4? atoll(argv[4]) : 50000;
  int pmax = argc>5? atoi(argv[5]) : 8;
  if(argc>6) rs = (uint32_t)atol(argv[6]);
  if(rs==0) rs=1;
  double t0 = cpu_now(), tnext=0;
  long long totalIter=0, cycles=0;

  for(int i=0;i<N;i++) a8[i] = (rnd()&1)? 1 : -1;
  a8[0]=1; sync_rev(); compute_c();
  long long E = energy_of(a8);
  bestE=E; memcpy(bestA,a8,N); save_best();
  long long lastImp = 0, it = 0;
  while(cpu_now()-t0 < tlimit){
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
    it++; totalIter++;
    if(E < bestE){ bestE=E; memcpy(bestA,a8,N); save_best(); lastImp=it; }
    if(it-lastImp > stall){
      cycles++;
      memcpy(a8,bestA,N);
      if(cycles % 20 == 0){ for(int i=0;i<N;i++) a8[i]=(rnd()&1)?1:-1; a8[0]=1; }
      else { int np = 1 + (int)(rnd()%(uint32_t)pmax); for(int t=0;t<np;t++){ int i=rnd()%N; a8[i]=-a8[i]; } }
      sync_rev(); compute_c();
      E = energy_of(a8);
      memset(tabuUntil,0,sizeof tabuUntil);
      it = 0; lastImp = 0;
    }
    if(cpu_now()-t0 >= tnext){
      tnext += 2.0;
      fprintf(stderr,"t=%.0f bestE=%lld iters=%lld cycles=%lld\n",cpu_now()-t0,bestE,totalIter,cycles);
    }
  }
  fprintf(stderr,"FINAL bestE=%lld iters=%lld cycles=%lld\n",bestE,totalIter,cycles);
  return 0;
}
