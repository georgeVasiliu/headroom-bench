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

static int d1[N], d2[N], Cd[N];

static void computeE(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; }
}

static inline void compute_d(int p, int *d){
  int ap = a[p];
  for(int k=1;k<N;k++){
    int s=0;
    if(p+k<N) s+=a[p+k];
    if(p-k>=0) s+=a[p-k];
    d[k] = -2*ap*s;
  }
}

static char fname[256];
static void save_best(long long be){
  FILE *f=fopen(fname,"w");
  for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
  fprintf(stderr,"best E=%lld score=%lld\n",be,15842000000LL/be);
}

/* flip set {p,q} delta; a must be current; C current */
static long long delta_pair(int p,int q){
  compute_d(p,d1);
  long long de1=0;
  for(int k=1;k<N;k++){ long long dd=d1[k]; de1 += 2LL*C[k]*dd + dd*dd; Cd[k]=C[k]+d1[k]; }
  a[p]=-a[p];
  compute_d(q,d2);
  long long de2=0;
  for(int k=1;k<N;k++){ long long dd=d2[k]; de2 += 2LL*Cd[k]*dd + dd*dd; }
  a[p]=-a[p];
  return de1+de2;
}

static void apply_pair(int p,int q){
  compute_d(p,d1);
  for(int k=1;k<N;k++){ long long dd=d1[k]; E += 2LL*C[k]*dd + dd*dd; C[k]+=d1[k]; }
  a[p]=-a[p];
  compute_d(q,d2);
  for(int k=1;k<N;k++){ long long dd=d2[k]; E += 2LL*C[k]*dd + dd*dd; C[k]+=d2[k]; }
  a[q]=-a[q];
}

static long long delta_single(int p){
  compute_d(p,d1);
  long long de=0;
  for(int k=1;k<N;k++){ long long dd=d1[k]; de += 2LL*C[k]*dd + dd*dd; }
  return de;
}
static void apply_single(int p){
  compute_d(p,d1);
  for(int k=1;k<N;k++){ long long dd=d1[k]; E += 2LL*C[k]*dd + dd*dd; C[k]+=d1[k]; }
  a[p]=-a[p];
}

static void rand_skew(void){
  for(int i=0;i<M;i++) a[i] = (xr()&1)?1:-1;
  for(int i=0;i<M;i++) a[N-1-i] = (i&1)? -a[i] : a[i];
}

static double tnow(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  int mode = argc>1? atoi(argv[1]) : 1;   /* 1 = skew pair flips, 0 = general single flips */
  rs = argc>2? strtoull(argv[2],0,10) : 12345;
  double tlim = argc>3? atof(argv[3]) : 10.0;
  int tmin = argc>4? atoi(argv[4]) : 5;
  int tmax = argc>5? atoi(argv[5]) : 20;
  int restart = argc>6? atoi(argv[6]) : 100000;
  snprintf(fname,sizeof fname,"%s",argc>7?argv[7]:"best.txt");

  bestE = LLONG_MAX;

  int tabu[M>N?M:N];
  long long iter=0;
  double start=tnow();
  long long lastimp=0;
  /* initial */
  if(mode==1) rand_skew(); else { for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1; }
  computeE();
  memset(tabu,0,sizeof tabu);

  while(1){
    if((iter & 255)==0 && tnow()-start > tlim) break;
    if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); lastimp=iter; }
    if(iter-lastimp > restart){ lastimp=iter; if(mode==1) rand_skew(); else for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1; computeE(); memset(tabu,0,sizeof tabu); continue; }
    long long bestdelta=LLONG_MAX; int bestj=-1;
    if(mode==1){
      for(int j=0;j<M;j++){
        long long de = delta_pair(j, N-1-j);
        if(tabu[j]>iter && E+de >= bestE) continue;
        if(de<bestdelta){ bestdelta=de; bestj=j; }
      }
      if(bestj<0) continue;
      apply_pair(bestj, N-1-bestj);
      tabu[bestj] = iter + tmin + (int)(xr()%(unsigned)(tmax-tmin+1));
    } else {
      for(int j=0;j<N;j++){
        long long de = delta_single(j);
        if(tabu[j]>iter && E+de >= bestE) continue;
        if(de<bestdelta){ bestdelta=de; bestj=j; }
      }
      if(bestj<0) continue;
      apply_single(bestj);
      tabu[bestj] = iter + tmin + (int)(xr()%(unsigned)(tmax-tmin+1));
    }
    iter++;
  }
  if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); }
  fprintf(stderr,"final bestE=%lld iters=%lld\n",bestE,iter);
  return 0;
}
