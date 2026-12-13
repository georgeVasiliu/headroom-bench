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
static inline void compute_d(int p, int *d){
  int ap=a[p];
  for(int k=1;k<N;k++){
    int s=0; if(p+k<N) s+=a[p+k]; if(p-k>=0) s+=a[p-k];
    d[k]=-2*ap*s;
  }
}
static long long delta_pair(int p,int q){
  compute_d(p,d1);
  long long de1=0;
  for(int k=1;k<N;k++){ long long dd=d1[k]; de1+=2LL*C[k]*dd+dd*dd; Cd[k]=C[k]+d1[k]; }
  a[p]=-a[p];
  compute_d(q,d2);
  long long de2=0;
  for(int k=1;k<N;k++){ long long dd=d2[k]; de2+=2LL*Cd[k]*dd+dd*dd; }
  a[p]=-a[p];
  return de1+de2;
}
static void apply_pair(int p,int q){
  compute_d(p,d1);
  for(int k=1;k<N;k++){ long long dd=d1[k]; E+=2LL*C[k]*dd+dd*dd; C[k]+=d1[k]; }
  a[p]=-a[p];
  compute_d(q,d2);
  for(int k=1;k<N;k++){ long long dd=d2[k]; E+=2LL*C[k]*dd+dd*dd; C[k]+=d2[k]; }
  a[q]=-a[q];
}
static long long delta_single(int p){
  compute_d(p,d1);
  long long de=0;
  for(int k=1;k<N;k++){ long long dd=d1[k]; de+=2LL*C[k]*dd+dd*dd; }
  return de;
}
static void apply_single(int p){
  compute_d(p,d1);
  for(int k=1;k<N;k++){ long long dd=d1[k]; E+=2LL*C[k]*dd+dd*dd; C[k]+=d1[k]; }
  a[p]=-a[p];
}
static double tnow(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  int mode = argc>1? atoi(argv[1]) : 0;   /* 0 general, 1 skew */
  int nvar = mode? M : N;
  rs = argc>2? strtoull(argv[2],0,10) : 7;
  double tlim = argc>3? atof(argv[3]) : 10.0;
  double tau = argc>4? atof(argv[4]) : 1.4;
  snprintf(fname,sizeof fname,"%s",argc>6?argv[6]:"eo.txt");
  const char*initf = argc>5?argv[5]:"";
  {
    FILE *f = initf[0]? fopen(initf,"r") : NULL;
    int n=0;
    if(f){ int ch; while((ch=fgetc(f))!=EOF){ if(ch=='+'){a[n++]=1;} else if(ch=='-'){a[n++]=-1;} if(n>=N) break; } fclose(f); }
    while(n<N) a[n++]=(xr()&1)?1:-1;
    if(mode) for(int i=0;i<M;i++){ /* force skew */ a[N-1-i] = (i&1)? -a[i] : a[i]; }
  }
  computeE();
  bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE);
  /* rank weights */
  double wsum=0, cum[256]; double w[256];
  for(int k=1;k<=nvar;k++){ w[k]=pow((double)k,-tau); wsum+=w[k]; }
  double acc=0; for(int k=1;k<=nvar;k++){ acc+=w[k]/wsum; cum[k]=acc; }
  double start=tnow();
  long long iter=0;
  while(1){
    if((iter&63)==0 && tnow()-start>tlim) break;
    iter++;
    long long de[256]; int idx[256];
    for(int j=0;j<nvar;j++){
      de[j] = mode? delta_pair(j,N-1-j) : delta_single(j);
      idx[j]=j;
    }
    /* sort ascending by de (insertion sort, small) */
    for(int i=1;i<nvar;i++){ long long v=de[i]; int iv=idx[i]; int j=i-1;
      while(j>=0 && de[j]>v){ de[j+1]=de[j]; idx[j+1]=idx[j]; j--; } de[j+1]=v; idx[j+1]=iv; }
    double u=urand(); int k=1; while(k<nvar && cum[k]<u) k++;
    int j=idx[k-1];
    if(mode) apply_pair(j,N-1-j); else apply_single(j);
    if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); }
  }
  if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); }
  fprintf(stderr,"final bestE=%lld iters=%lld\n",bestE,iter);
  return 0;
}
