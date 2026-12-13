#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#ifndef N
#define N 178
#endif
#ifndef M
#define M 89
#endif

static int a[N], C[N], best_a[N];
static long long E, bestE;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (xr()>>11)*(1.0/9007199254740992.0); }

static char fname[256];
static void computeE(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; }
}
static void save_best(long long be){
  FILE *f=fopen(fname,"w");
  for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"best E=%lld score=%lld\n",be,15842000000LL/be);
}

static inline void flip_single(int p){
  int ap=a[p]; long long de=0;
  for(int k=1;k<N;k++){
    int s=0; int i1=p+k, i2=p-k;
    if(i1<N) s+=a[i1];
    if(i2>=0) s+=a[i2];
    int d=-2*ap*s;
    de += 2LL*C[k]*d + (long long)d*d;
    C[k]+=d;
  }
  a[p]=-a[p]; E+=de;
}
/* variable j flip */
static inline void flip_var(int j,int skew){
  if(skew){ flip_single(j); flip_single(N-1-j); }
  else flip_single(j);
}
static double tnow(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  int skew = argc>1? atoi(argv[1]) : 0;
  int w = argc>2? atoi(argv[2]) : 12;
  rs = argc>3? strtoull(argv[3],0,10) : 12345;
  double tlim = argc>4? atof(argv[4]) : 10.0;
  double acc = argc>5? atof(argv[5]) : 0.02;
  int nvar = skew? M : N;
  snprintf(fname,sizeof fname,"%s",argc>6?argv[6]:"lns.txt");
  if(w>nvar) w=nvar;
  int nsub = 1<<w;

  bestE=LLONG_MAX;
  for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
  if(skew) for(int i=0;i<M;i++) a[N-1-i] = (i&1)? -a[i] : a[i];
  computeE();

  int vars[32];
  int a0[N], C0[N];
  long long E0;
  double start=tnow();
  long long iters=0, nowin=0;
  bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE);

  while(1){
    if((iters&15)==0 && tnow()-start>tlim) break;
    iters++;
    /* pick window */
    for(int i=0;i<w;i++){
      int ok;
      do{ ok=1; int v=(int)(xr()%(unsigned)nvar); for(int t=0;t<i;t++) if(vars[t]==v){ok=0;break;} vars[i]=v; }while(!ok);
    }
    memcpy(a0,a,sizeof a); memcpy(C0,C,sizeof C); E0=E;
    long long winBest=E0; unsigned bestmask=0;
    for(int t=1;t<nsub;t++){
      int b=__builtin_ctz(t);
      flip_var(vars[b],skew);
      if(E<winBest){ winBest=E; bestmask=(unsigned)t; }
    }
    /* restore */
    memcpy(a,a0,sizeof a); memcpy(C,C0,sizeof C); E=E0;
    /* apply best mask (gray code) */
    unsigned g = bestmask ^ (bestmask>>1);
    for(int b=0;b<w;b++) if(g>>b & 1) flip_var(vars[b],skew);
    if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); nowin=0; }
    else if(E>E0){ if(urand()<acc){} else { memcpy(a,a0,sizeof a); memcpy(C,C0,sizeof C); E=E0; } }
    nowin++;
    if(nowin>2000){ /* perturb */
      nowin=0;
      int k=2+(int)(xr()%5);
      for(int t=0;t<k;t++) flip_var((int)(xr()%(unsigned)nvar),skew);
      if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); }
    }
  }
  fprintf(stderr,"final bestE=%lld iters=%lld\n",bestE,iters);
  return 0;
}
