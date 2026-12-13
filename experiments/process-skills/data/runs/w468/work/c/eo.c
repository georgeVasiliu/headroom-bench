#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

static int N;
static int a[512],C[512];
static long long E;
static int dtmp[512];
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(uint64_t)n); }
static long long compute_E(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void recompute_C(void){ for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;} E=compute_E(); }
static inline long long calc_delta(int j){
  int aj=a[j]; long long dE=0;
  for(int k=1;k<N;k++){
    int s=0;
    if(j-k>=0) s+=a[j-k];
    if(j+k<N) s+=a[j+k];
    int d=-2*aj*s; dtmp[k]=d;
    dE += 2*(long long)C[k]*d+(long long)d*d;
  }
  return dE;
}
static inline void apply_j(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){ int s=0; if(j-k>=0)s+=a[j-k]; if(j+k<N)s+=a[j+k]; C[k]+=-2*aj*s; }
  a[j]=-a[j];
}
static long long bestE; static int besta[512];
static void save_best(const char*p){ FILE*f=fopen(p,"w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }

int main(int argc,char**argv){
  N=argc>1?atoi(argv[1]):178;
  double tlimit=argc>2?atof(argv[2]):5.0;
  unsigned long long seed=argc>3?strtoull(argv[3],0,10):1;
  const char*out=argc>4?argv[4]:"best.txt";
  double tau=argc>5?atof(argv[5]):1.4;
  rs=seed*2654435761ull+88172645463325252ull; if(!rs)rs=1; for(int i=0;i<20;i++) rnd();
  /* cumulative distribution for rank selection */
  double *cum=malloc(sizeof(double)*(N+1)); double s=0;
  for(int k=1;k<=N;k++){ s+=pow((double)k,-tau); cum[k]=s; }
  for(int k=1;k<=N;k++) cum[k]/=s;
  bestE=(long long)1<<62;
  clock_t t0=clock();
  long long steps=0;
  int idx[512]; long long dv[512]; int dsave[512];
  while(1){
    if((steps&255)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit) break; }
    for(int p=0;p<N;p++) a[p]=(rnd()&1)?1:-1;
    recompute_C();
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(int)*N); save_best(out); }
    while(1){
      if((steps&255)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit) goto done; }
      for(int p=0;p<N;p++){ dv[p]=calc_delta(p); }
      /* sort by delta ascending -> rank1 = most improving */
      for(int p=0;p<N;p++) idx[p]=p;
      for(int p=1;p<N;p++){ long long v=dv[p]; int ii=idx[p]; int q=p-1; while(q>=0 && dv[q]>v){ dv[q+1]=dv[q]; idx[q+1]=idx[q]; q--; } dv[q+1]=v; idx[q+1]=ii; }
      double r=(double)(rnd()>>11)/(double)(1ull<<53);
      int k=1; while(k<N && cum[k]<r) k++;
      int j=idx[k-1];
      calc_delta(j); memcpy(dsave,dtmp,sizeof(int)*N);
      memcpy(dtmp,dsave,sizeof(int)*N);
      apply_j(j); E+=dv[k-1];
      steps++;
      if((steps&1023)==0) E=compute_E();
      if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(int)*N); save_best(out); if(bestE==0) goto done; }
    }
  }
done:
  printf("N=%d bestE=%lld steps=%lld\n",N,bestE,steps);
  save_best(out);
  return 0;
}
