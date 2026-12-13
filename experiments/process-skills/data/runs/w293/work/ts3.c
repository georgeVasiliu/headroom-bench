#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
static int N;
static int *A;           // N*N
#define AV(i,j) A[(size_t)(i)*N+(j)]
static int *x,*bestx;
static long long *h;
static long long Ecur,Ebest;
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(uint64_t)n); }
static void buildA(void){
  memset(A,0,sizeof(int)*(size_t)N*N);
  for(int d=1;d<=N;d++){ int K=N/d;
    for(int m=1;m<=K;m++) for(int k=1;k<=m;k++){ int i=k*d-1;
      for(int l=1;l<=m;l++) AV(i,l*d-1)++; } } }
static long long energy(int*xv){ long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=xv[i-1]; E+=t*t; } } return E; }
static void seth(void){ for(int i=0;i<N;i++){ long long s=0; int*Ai=&AV(i,0); for(int j=0;j<N;j++) s+=(long long)Ai[j]*x[j]; h[i]=s; } }
static void savebest(void){ FILE*f=fopen("best.txt","w"); for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void consider(long long E){ if(E<Ebest){ Ebest=E; memcpy(bestx,x,sizeof(int)*N); savebest(); } }
static int *tabu_until;
static long long tabu(int iters,int tmin,int tmax,int*outbest){
  long long be=Ecur; int*bx=malloc(sizeof(int)*N); memcpy(bx,x,sizeof(int)*N);
  for(int i=0;i<N;i++) tabu_until[i]=0;
  for(int it=1; it<=iters; it++){
    int bi=-1; long long bd=0;
    for(int i=0;i<N;i++){
      long long d = -4LL*x[i]*h[i] + 4LL*AV(i,i);
      if(tabu_until[i] > it && !(Ecur+d < be)) continue;
      if(bi<0 || d<bd){ bd=d; bi=i; }
    }
    if(bi<0){ for(int i=0;i<N;i++){ long long d=-4LL*x[i]*h[i]+4LL*AV(i,i); if(bi<0||d<bd){bd=d;bi=i;} } }
    int xi=x[bi]; x[bi]=-xi; Ecur+=bd;
    int*Ai=&AV(bi,0); for(int j=0;j<N;j++) h[j] -= 2LL*xi*Ai[j];
    tabu_until[bi]= it + tmin + rndi(tmax-tmin+1);
    if(Ecur<be){ be=Ecur; memcpy(bx,x,sizeof(int)*N); }
    consider(Ecur);
  }
  memcpy(outbest,bx,sizeof(int)*N); free(bx); return be;
}
static void setfrom(int*s){ memcpy(x,s,sizeof(int)*N); Ecur=energy(x); seth(); }
// two-flip descent: repeat best improving pair flip
static void twoflip(void){
  static long long *base=0; if(!base) base=malloc(sizeof(long long)*N);
  int improved=1;
  while(improved){
    improved=0;
    for(int i=0;i<N;i++) base[i]=-4LL*x[i]*h[i]+4LL*AV(i,i);
    long long bd=0; int bi=-1,bj=-1;
    for(int i=0;i<N;i++){
      long long bx4=base[i]; int xi=x[i];
      for(int j=i+1;j<N;j++){
        long long d = bx4 + base[j] + 8LL*xi*x[j]*AV(i,j);
        if(d<bd){ bd=d; bi=i; bj=j; }
      }
    }
    if(bi>=0){
      improved=1;
      int a=bi,b=bj;
      int xa=x[a]; x[a]=-xa; Ecur += -4LL*xa*h[a]+4LL*AV(a,a); { int*Aa=&AV(a,0); for(int j=0;j<N;j++) h[j]-=2LL*xa*Aa[j]; }
      int xb=x[b]; x[b]=-xb; Ecur += -4LL*xb*h[b]+4LL*AV(b,b); { int*Ab=&AV(b,0); for(int j=0;j<N;j++) h[j]-=2LL*xb*Ab[j]; }
      consider(Ecur);
    }
  }
}
int main(int argc,char**argv){
  N = argc>1? atoi(argv[1]) : 650;
  double tlimit = argc>2? atof(argv[2]) : 10.0;
  rs = argc>3? strtoull(argv[3],0,10) : 12345; if(!rs) rs=999;
  int iters = argc>4? atoi(argv[4]) : 3000;
  int tmin = argc>5? atoi(argv[5]) : 3;
  int tmax = argc>6? atoi(argv[6]) : 8;
  int pk = argc>7? atoi(argv[7]) : 2;
  int pr = argc>8? atoi(argv[8]) : 6;
  A=malloc(sizeof(int)*(size_t)N*N); x=malloc(sizeof(int)*N); bestx=malloc(sizeof(int)*N);
  h=malloc(sizeof(long long)*N); tabu_until=malloc(sizeof(int)*N);
  buildA();
  Ebest=(long long)1<<62;
  clock_t t0=clock();
  int *cur=malloc(sizeof(int)*N), *tmp=malloc(sizeof(int)*N);
  for(int i=0;i<N;i++) cur[i]=(rnd()&1)?1:-1;
  setfrom(cur); twoflip(); consider(Ecur);
  long long rounds=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) break;
    tabu(iters,tmin,tmax,tmp);
    setfrom(tmp); twoflip();
    memcpy(cur,x,sizeof(int)*N);
    int k = pk + rndi(pr);
    for(int t=0;t<k;t++){ int i=rndi(N); int xi=x[i]; x[i]=-xi; Ecur += -4LL*xi*h[i]+4LL*AV(i,i);
      int*Ai=&AV(i,0); for(int j=0;j<N;j++) h[j]-=2LL*xi*Ai[j]; }
    consider(Ecur);
    memcpy(cur,x,sizeof(int)*N);
    rounds++;
  }
  long long LB=0; for(int d=1;d<=N;d++){int K=N/d; LB+=(K+1)/2;}
  fprintf(stderr,"N=%d rounds %lld best %lld LB %lld ratio %.2f\n",N,rounds,Ebest,LB,(double)Ebest/LB);
  return 0;
}
