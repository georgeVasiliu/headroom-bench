#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1], Kd[N+1], W[N*N], diag[N+1];
static long long H[N+1], E;
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline long long delta(int i){ return -4LL*x[i]*(H[i]-(long long)diag[i]*x[i]); }
static inline void flip(int i){
  int j, *row=&W[(i-1)*N]; int old=x[i]; x[i]=-old; long long dH=-2LL*old;
  for(j=0;j<N;j++) H[j+1]+=dH*row[j];
}
static void initW(void){
  int d,l,lp,i;
  for(d=1;d<=N;d++) Kd[d]=N/d;
  memset(W,0,sizeof(W));
  for(d=1;d<=N;d++){int K=Kd[d];
    for(l=1;l<=K;l++) for(lp=1;lp<=K;lp++){int mx=l>lp?l:lp; W[(l*d-1)*N+(lp*d-1)]+=K-mx+1;}
  }
  for(i=1;i<=N;i++) diag[i]=W[(i-1)*N+(i-1)];
}
static void initH(void){ int i,j; for(i=1;i<=N;i++){long long s=0; int*row=&W[(i-1)*N]; for(j=1;j<=N;j++) s+=(long long)row[j-1]*x[j]; H[i]=s;} }
static long long computeE(void){ long long s=0; int d,i,t; for(d=1;d<=N;d++){t=0;for(i=d;i<=N;i+=d){t+=x[i];s+=(long long)t*t;}} return s; }
static void randinit(void){ int i; for(i=1;i<=N;i++) x[i]=(xr()&1)?1:-1; initH(); E=computeE(); }
static void save(const char*p,long long e){ FILE*f=fopen(p,"w"); int i; for(i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static int log_[200000], nlog;
static void descend(void){
  for(;;){ long long best=0; int bi=-1,i;
    for(i=1;i<=N;i++){ long long d=delta(i); if(d<best){best=d;bi=i;} }
    if(bi<0) break; E+=best; flip(bi); log_[nlog++]=bi;
  }
}
static void undoAll(void){ int q; for(q=nlog-1;q>=0;q--){ int p=log_[q]; E+=delta(p); flip(p);} nlog=0; }
int main(int argc,char**argv){
  int mode=atoi(argv[1]); rs=strtoull(argv[2],0,10)|1; double tlimit=atof(argv[3]); const char*out=argv[4];
  double Tacc=atof(argv[5]); int kmin=atoi(argv[6]); int kmax=atoi(argv[7]); int limit=atoi(argv[8]); double kickp=0;
  initW(); clock_t c0=clock();
  long long bestE=1LL<<60; long long curE; int restarts=0, iter=0;
  while((double)(clock()-c0)/CLOCKS_PER_SEC<tlimit){
    randinit(); nlog=0; descend(); restarts++; curE=E;
    if(curE<bestE){bestE=curE; save(out,bestE); printf("R%d best %lld t=%.1f\n",restarts,bestE,(double)(clock()-c0)/CLOCKS_PER_SEC); fflush(stdout);}
    int sinceimp=0;
    while(sinceimp<limit && (double)(clock()-c0)/CLOCKS_PER_SEC<tlimit){
      nlog=0; iter++;
      if(mode==0){ int k=kmin+(int)(urand()*(kmax-kmin+1)),q; for(q=0;q<k;q++){int p=1+(int)(urand()*N); E+=delta(p); flip(p); log_[nlog++]=p;} }
      else if(mode==1){ int L=5+(int)(urand()*40); int st=1+(int)(urand()*(N-L)); int q; for(q=0;q<L;q++){int p=st+q; E+=delta(p); flip(p); log_[nlog++]=p;} }
      else { int q; for(q=1;q<=N;q++) if(urand()<kickp){ E+=delta(q); flip(q); log_[nlog++]=q; } }
      descend(); sinceimp++;
      if(E<bestE){bestE=E; save(out,bestE); printf("best %lld t=%.1f iter %d\n",bestE,(double)(clock()-c0)/CLOCKS_PER_SEC,iter); fflush(stdout); sinceimp=0; curE=E; }
      else if(E<curE || urand()<exp(-(double)(E-curE)/Tacc)) curE=E;
      else undoAll();
    }
  }
  printf("DONE best %lld\n",bestE);
  return 0;
}
