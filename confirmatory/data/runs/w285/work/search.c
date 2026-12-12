#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#include <math.h>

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
  fputc('\n',f); fclose(f);
  fprintf(stderr,"best E=%lld score=%lld\n",be,15842000000LL/be);
}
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
static void rand_all(void){ for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1; }

static double tnow(void){ return (double)clock()/CLOCKS_PER_SEC; }

/* descent to local optimum with best-improvement flips; mode 1 skew */
static void descend(int mode){
  for(;;){
    long long bd=0; int bj=-1;
    if(mode==1){
      for(int j=0;j<M;j++){ long long de=delta_pair(j,N-1-j); if(de<bd){bd=de;bj=j;} }
      if(bj<0) return; apply_pair(bj,N-1-bj);
    } else {
      for(int j=0;j<N;j++){ long long de=delta_single(j); if(de<bd){bd=de;bj=j;} }
      if(bj<0) return; apply_single(bj);
    }
  }
}

int main(int argc,char**argv){
  int alg = argc>1? atoi(argv[1]) : 0;   /* 0 = SA, 1 = ILS */
  int mode = argc>2? atoi(argv[2]) : 1;  /* 1 skew, 0 general */
  rs = argc>3? strtoull(argv[3],0,10) : 12345;
  double tlim = argc>4? atof(argv[4]) : 10.0;
  snprintf(fname,sizeof fname,"%s",argc>7?argv[7]:"best.txt");
  double T0 = argc>5? atof(argv[5]) : 8.0;
  double T1 = argc>6? atof(argv[6]) : 0.6;

  bestE=LLONG_MAX;
  double start=tnow();
  if(mode==1) rand_skew(); else rand_all();
  computeE();
  long long iter=0;

  if(alg==0){
    /* SA with repeated annealing cycles, restart from best */
    double T=T0;
    double cool;
    long long cycLen = 200000;
    cool = pow(T1/T0, 1.0/ (double)cycLen);
    while(1){
      if((iter&1023)==0 && tnow()-start>tlim) break;
      int j = (int)(xr()% (unsigned)(mode==1?M:N));
      long long de;
      if(mode==1) de=delta_pair(j,N-1-j); else de=delta_single(j);
      if(de<=0 || urand() < exp(-(double)de/T)){
        if(mode==1) apply_pair(j,N-1-j); else apply_single(j);
        if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); }
      }
      iter++; T*=cool;
      if(T<T1){
        T=T0;
        /* restart from best */
        memcpy(a,best_a,sizeof a); computeE();
      }
    }
  } else {
    /* ILS: descend, perturb k random flips, descend, accept if not much worse */
    descend(mode);
    if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); }
    long long cur=E;
    while(1){
      if(tnow()-start>tlim) break;
      int k = 1 + (int)(xr()%3);
      for(int t=0;t<k;t++){
        int j=(int)(xr()%(unsigned)(mode==1?M:N));
        if(mode==1) apply_pair(j,N-1-j); else apply_single(j);
      }
      descend(mode);
      iter++;
      if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); }
      if(E<=cur || urand()<0.02){ cur=E; }
      else { memcpy(a,best_a,sizeof a); computeE(); cur=E; }
    }
  }
  fprintf(stderr,"final bestE=%lld iters=%lld\n",bestE,iter);
  return 0;
}
