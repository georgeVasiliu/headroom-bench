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
static inline double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static long long energy(int*xv){
  long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=xv[i-1]; E+=t*t; } }
  return E;
}
static void buildA(void){
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){
    int K=N/d;
    for(int m=1;m<=K;m++){
      for(int k=1;k<=m;k++){ int i=k*d-1;
        for(int l=1;l<=m;l++){ A[i][l*d-1]++; }
      }
    }
  }
}
static void seth(void){ for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) s+=(long long)A[i][j]*x[j]; h[i]=s; } }

static void savebest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static void consider(long long E){
  if(E<Ebest){ Ebest=E; memcpy(bestx,x,sizeof(x)); savebest("best.txt"); fprintf(stderr,"new best %lld\n",E); }
}

// tabu search from current x; returns after iters iterations
static void tabu(int iters,int tmin,int tmax){
  static int tabu_until[N];
  for(int i=0;i<N;i++) tabu_until[i]=0;
  for(int it=1; it<=iters; it++){
    int bi=-1; long long bd=0; 
    for(int i=0;i<N;i++){
      long long d = -4LL*x[i]*h[i] + 4LL*A[i][i];
      int istabu = (tabu_until[i] > it);
      if(istabu && !(Ecur+d < Ebest)) continue;
      if(bi<0 || d<bd){ bd=d; bi=i; }
    }
    if(bi<0){ // all tabu: pick best overall
      for(int i=0;i<N;i++){ long long d=-4LL*x[i]*h[i]+4LL*A[i][i]; if(bi<0||d<bd){bd=d;bi=i;} }
    }
    int xi=x[bi];
    x[bi]=-xi; Ecur+=bd;
    for(int j=0;j<N;j++) h[j] -= 2LL*xi*A[bi][j];
    tabu_until[bi]= it + tmin + rndi(tmax-tmin+1);
    consider(Ecur);
  }
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  rs = argc>2? strtoull(argv[2],0,10) : 12345;
  if(rs==0) rs=999;
  buildA();
  Ebest = (long long)1<<62;
  clock_t t0=clock();
  long long restarts=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    // random start
    for(int i=0;i<N;i++) x[i]= (rnd()&1)?1:-1;
    Ecur=energy(x); seth();
    consider(Ecur);
    int rounds = 30;
    for(int r=0;r<rounds;r++){
      tabu(3000, 8, 20);
      // perturb
      int k = 5 + rndi(15);
      for(int t=0;t<k;t++){ int i=rndi(N); int xi=x[i]; x[i]=-xi; Ecur += -4LL*xi*h[i]+4LL*A[i][i];
        for(int j=0;j<N;j++) h[j]-=2LL*xi*A[i][j]; }
      consider(Ecur);
    }
    restarts++;
  }
  fprintf(stderr,"restarts %lld best %lld\n",restarts,Ebest);
  printf("%lld\n",Ebest);
  return 0;
}
