#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 650
static int32_t W[N][N];
static int32_t sig[N];
static int64_t h[N];
static int8_t x[N];
static int64_t Ecur;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(uint64_t)n); }

static int64_t computeE(void){
  int64_t e=0;
  for(int i=0;i<N;i++) e+=sig[i];
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) e+=2LL*W[i][j]*(int64_t)x[i]*x[j];
  return e;
}
static void computeH(void){
  for(int i=0;i<N;i++){ int64_t s=0; for(int j=0;j<N;j++) if(j!=i) s+=W[i][j]*(int64_t)x[j]; h[i]=s; }
}
static void flip(int i){ // update
  int8_t xi=x[i]; x[i]=-xi;
  int64_t d=-2LL*xi;
  for(int j=0;j<N;j++) h[j]+=W[i][j]*d;
  Ecur += -4LL*xi*h[i];
}

int main(int argc,char**argv){
  // build weights
  for(int i=1;i<=N;i++){ for(int d=1;d<=i;d++) if(i%d==0) sig[i-1]+=d; }
  for(int i=1;i<=N;i++) for(int j=1;j<=N;j++) if(i!=j){
      int g=(i<j?i:j), a=(i<j?i:j), b=(i<j?j:i);
      int gg=a; while(b%gg){ int t=b%gg; b=gg; gg=t; } // gcd(a,b)
      int s=0; for(int d=1;d<=gg;d++) if(gg%d==0) s+=d;
      W[i-1][j-1]=(int32_t)((int64_t)(i<j?i:j)*s/gg);
  }
  int64_t seed = argc>1? atoll(argv[1]) : 12345;
  rs = seed*2862933555777941757ULL + 3037000493ULL;
  if(!rs) rs=88172645463325252ULL;
  long long iters_per_restart = argc>2? atoll(argv[2]) : 200000;
  long long total_restarts = argc>3? atoll(argv[3]) : 1000000;
  double time_limit = argc>4? atof(argv[4]) : 15.0;
  int64_t bestE = INT64_MAX; int8_t bestx[N];
  int tenure_base = 20;
  for(long long r=0;r<total_restarts;r++){
    for(int i=0;i<N;i++) x[i] = (rnd()&1)?1:-1;
    computeH(); Ecur=computeE();
    // greedy descent
    int improved=1;
    while(improved){
      improved=0;
      for(int i=0;i<N;i++){
        int64_t dlt=-4LL*x[i]*h[i];
        if(dlt<0){ flip(i); improved=1; }
      }
    }
    int *tabu = calloc(N,sizeof(int)); long long iter=0;
    long long stall=0;
    int64_t localbest=Ecur;
    while(iter<iters_per_restart){
      iter++;
      int besti=-1; int64_t bestd=0;
      for(int i=0;i<N;i++){
        int64_t dlt=-4LL*x[i]*h[i];
        if(tabu[i]>iter) { if(!(Ecur+dlt<bestE)) continue; }
        if(besti<0 || dlt<bestd){ bestd=dlt; besti=i; }
      }
      if(besti<0){ // all tabu: pick random
        besti=rndint(N);
      }
      flip(besti);
      tabu[besti]=iter+tenure_base+rndint(30);
      if(Ecur<localbest){ localbest=Ecur; stall=0; } else stall++;
      if(Ecur<bestE){
        bestE=Ecur; memcpy(bestx,x,N);
        FILE*f=fopen("best.txt","w");
        for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',f);
        fputc('\n',f); fclose(f);
        fprintf(stderr,"r=%lld it=%lld bestE=%lld\n",r,iter,(long long)bestE);
      }
      if(stall>5000){ // perturb: restart from best-so-far with random kicks
        memcpy(x,bestx,N);
        int k=2+rndint(6);
        for(int t=0;t<k;t++) x[rndint(N)] = (rnd()&1)?1:-1;
        computeH(); Ecur=computeE(); localbest=Ecur; stall=0;
      }
    }
    free(tabu);
  }
  fprintf(stderr,"FINAL bestE=%lld\n",(long long)bestE);
  return 0;
}
