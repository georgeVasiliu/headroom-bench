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
static void initH(void){ int i,j; for(i=1;i<=N;i++){long long s=0; int*row=&W[(i-1)*N]; for(j=1;j<=N;j++) s+= (long long)row[j-1]*x[j]; H[i]=s;} }
static long long computeE(void){ long long s=0; int d,i,t; for(d=1;d<=N;d++){t=0;for(i=d;i<=N;i+=d){t+=x[i];s+=(long long)t*t;}} return s; }
static void randinit(void){ int i; for(i=1;i<=N;i++) x[i]=(xr()&1)?1:-1; initH(); E=computeE(); }
static void descend(void){
  for(;;){ long long best=0; int bi=-1,i;
    for(i=1;i<=N;i++){ long long d=delta(i); if(d<best){best=d;bi=i;} }
    if(bi<0) break; E+=best; flip(bi);
  }
}
static void save(const char*path,long long e){ FILE*f=fopen(path,"w"); int i; for(i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
  int mode=atoi(argv[1]); rs=strtoull(argv[2],0,10)|1; double tlimit=atof(argv[3]); const char*out=argv[4];
  double t0=atof(argv[5]);
  initW(); clock_t c0=clock();
  long long bestE=1LL<<60; int i;
  if(mode==1){ /* ILS: descend + kicks */
    int restarts=0;
    while((double)(clock()-c0)/CLOCKS_PER_SEC < tlimit){
      randinit(); descend(); restarts++;
      long long curE=E;
      if(curE<bestE){bestE=curE; save(out,bestE); printf("r%d new best %lld\n",restarts,bestE); fflush(stdout);}
      int sinceimp=0;
      while(sinceimp<300 && (double)(clock()-c0)/CLOCKS_PER_SEC < tlimit){
        int k=2+(int)(urand()*7), q;
        for(q=0;q<k;q++){ int p=1+(int)(urand()*N); E+=delta(p); flip(p); }
        descend(); sinceimp++;
        if(E<bestE){bestE=E; save(out,bestE); printf("r%d best %lld t=%.1f\n",restarts,bestE,(double)(clock()-c0)/CLOCKS_PER_SEC); fflush(stdout); sinceimp=0; curE=E;}
        else if(E<=curE+ (long long)(t0)) { curE=E; }
        else { /* revert to curE by kicking back: just accept anyway sometimes */ if(urand()<0.02) curE=E; }
      }
    }
  } else { /* SA */
    int restarts=0;
    while((double)(clock()-c0)/CLOCKS_PER_SEC < tlimit){
      randinit(); restarts++;
      double T=t0, Tmin=0.30; long long it;
      while(T>Tmin){
        long long per=N*30;
        for(it=0;it<per;it++){
          int p=1+(int)(urand()*N); long long d=delta(p);
          if(d<=0 || urand()<exp(-(double)d/T)){ E+=d; flip(p); if(E<bestE){bestE=E; save(out,bestE); printf("r%d T%.2f best %lld t=%.1f\n",restarts,T,bestE,(double)(clock()-c0)/CLOCKS_PER_SEC); fflush(stdout);} }
        }
        T*=0.93;
        if((double)(clock()-c0)/CLOCKS_PER_SEC>=tlimit) break;
      }
      descend(); if(E<bestE){bestE=E; save(out,bestE); printf("r%d final best %lld\n",restarts,bestE); fflush(stdout);}
    }
  }
  printf("DONE best %lld\n",bestE);
  return 0;
}
