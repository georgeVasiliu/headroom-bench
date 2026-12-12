#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
#define N 650
static int A[N][N];
static int x[N];
static long long h[N];
static long long Ecur, Ebest;
static int bestx[N];
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()% (uint64_t)n); }
static void buildA(void){
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){ int K=N/d;
    for(int m=1;m<=K;m++) for(int k=1;k<=m;k++){ int i=k*d-1;
      for(int l=1;l<=m;l++) A[i][l*d-1]++; } } }
static long long energy(int*xv){ long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=xv[i-1]; E+=t*t; } } return E; }
static void seth(void){ for(int i=0;i<N;i++){ long long s=0; const int*Ai=A[i]; for(int j=0;j<N;j++) s+=(long long)Ai[j]*x[j]; h[i]=s; } }
static void savebest(const char*p){ FILE*f=fopen(p,"w"); for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void consider(long long E){ if(E<Ebest){ Ebest=E; memcpy(bestx,x,sizeof(x)); savebest("best.txt"); } }
static int tabu_until[N];
static long long tabu(int iters,int tmin,int tmax,int*outbest){
  // returns best energy seen in this run; outbest gets that x
  long long be=Ecur; int bx[N]; memcpy(bx,x,sizeof(x));
  for(int i=0;i<N;i++) tabu_until[i]=0;
  for(int it=1; it<=iters; it++){
    int bi=-1; long long bd=0;
    for(int i=0;i<N;i++){
      long long d = -4LL*x[i]*h[i] + 4LL*A[i][i];
      if(tabu_until[i] > it && !(Ecur+d < be)) continue;
      if(bi<0 || d<bd){ bd=d; bi=i; }
    }
    if(bi<0){ for(int i=0;i<N;i++){ long long d=-4LL*x[i]*h[i]+4LL*A[i][i]; if(bi<0||d<bd){bd=d;bi=i;} } }
    int xi=x[bi]; x[bi]=-xi; Ecur+=bd;
    const int*Ai=A[bi]; for(int j=0;j<N;j++) h[j] -= 2LL*xi*Ai[j];
    tabu_until[bi]= it + tmin + rndi(tmax-tmin+1);
    if(Ecur<be){ be=Ecur; memcpy(bx,x,sizeof(x)); }
    consider(Ecur);
  }
  memcpy(outbest,bx,sizeof(bx)); return be;
}
static void setfrom(int*s){ memcpy(x,s,sizeof(x)); Ecur=energy(x); seth(); }
int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  rs = argc>2? strtoull(argv[2],0,10) : 12345; if(!rs) rs=999;
  int iters = argc>3? atoi(argv[3]) : 20000;
  int tmin = argc>4? atoi(argv[4]) : 10;
  int tmax = argc>5? atoi(argv[5]) : 30;
  int pk = argc>6? atoi(argv[6]) : 8;
  int pr = argc>7? atoi(argv[7]) : 30;
  buildA();
  Ebest=(long long)1<<62;
  clock_t t0=clock();
  int cur[N], tmp[N];
  for(int i=0;i<N;i++) cur[i]= (rnd()&1)?1:-1;
  setfrom(cur); consider(Ecur);
  long long rounds=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) break;
    long long be = tabu(iters,tmin,tmax,tmp);
    memcpy(cur,tmp,sizeof(cur));
    // perturb cur
    setfrom(cur);
    int k = pk + rndi(pr);
    for(int t=0;t<k;t++){ int i=rndi(N); int xi=x[i]; x[i]=-xi; Ecur += -4LL*xi*h[i]+4LL*A[i][i];
      const int*Ai=A[i]; for(int j=0;j<N;j++) h[j]-=2LL*xi*Ai[j]; }
    consider(Ecur);
    memcpy(cur,x,sizeof(cur));
    rounds++;
  }
  fprintf(stderr,"rounds %lld best %lld\n",rounds,Ebest);
  printf("%lld\n",Ebest);
  return 0;
}
