#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>

#define N 178
static int n = N;
static int a[N];
static int C[N];
static long long E;
static long long bestE;
static int besta[N];
static unsigned long long rs;

static inline unsigned long long rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }

static void init_state(void){
  for(int i=0;i<n;i++) a[i] = (rnd()&1ULL)?1:-1;
  a[0]=1;
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<n;k++) E += (long long)C[k]*C[k];
}

static inline int delta_flip(int p){
  int ap = a[p];
  long long d = 0;
  for(int k=1;k<n;k++){
    int s=0;
    if(p+k<n) s += a[p+k];
    if(p-k>=0) s += a[p-k];
    if(s){
      int dk = -2*ap*s;
      d += 2*C[k]*dk + dk*dk;
    }
  }
  return (int)d;
}

static inline void do_flip(int p){
  int ap = a[p];
  for(int k=1;k<n;k++){
    int s=0;
    if(p+k<n) s += a[p+k];
    if(p-k>=0) s += a[p-k];
    if(s){ int dk=-2*ap*s; C[k]+=dk; }
  }
  a[p] = -ap;
  E = 0; for(int k=1;k<n;k++) E += (long long)C[k]*C[k];
}

static double elapsed(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  double tlimit = argc>1 ? atof(argv[1]) : 30.0;
  rs = argc>2 ? strtoull(argv[2],0,10) : 88172645463325252ULL;
  if(!rs) rs = 123456789ULL;
  int tlo = argc>3 ? atoi(argv[3]) : 40;
  int thi = argc>4 ? atoi(argv[4]) : 90;
  int stag = argc>5 ? atoi(argv[5]) : 4000;
  bestE = 1LL<<60;
  long long iters=0, restarts=0;
  double t0 = elapsed();
  int runbest;
  int *tabu = calloc(N,sizeof(int));
  long long iter = 0;
  while(elapsed()-t0 < tlimit){
    init_state();
    runbest = (int)E;
    if(E < bestE){ bestE=E; memcpy(besta,a,sizeof(a)); }
    memset(tabu,0,sizeof(int)*N);
    int since = 0;
    while(elapsed()-t0 < tlimit){
      // pick best flip
      int bd = INT_MAX, bp = -1, ties=0;
      for(int p=0;p<n;p++){
        int d = delta_flip(p);
        int istabu = (tabu[p] > iter);
        if(istabu && !(E + d < bestE)) continue;
        if(d < bd){ bd = d; bp = p; ties = 1; }
        else if(d == bd){ ties++; if((rnd()%(unsigned)ties)==0) bp = p; }
      }
      if(bp < 0) break;
      do_flip(bp);
      iter++;
      iters++;
      tabu[bp] = (int)iter + tlo + (int)(rnd()%(unsigned)(thi-tlo+1));
      if(E < bestE){ bestE = E; memcpy(besta,a,sizeof(a)); since=0; }
      else { since++;
        if(E < runbest){ runbest=(int)E; since=0; }
      }
      if(since > stag) break;
    }
    restarts++;
  }
  printf("bestE %lld iters %lld restarts %lld time %.1f\n", bestE, iters, restarts, elapsed()-t0);
  char s[N+2]; s[0]='>';
  for(int i=0;i<n;i++) s[i+1] = a[i]>0?'+':'-';
  s[n+1]=0;
  printf("%s\n", s);
  printf("BEST ");
  for(int i=0;i<n;i++) putchar(besta[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
