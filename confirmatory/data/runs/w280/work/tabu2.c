#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>

#define N 650
static int16_t A[N][N];
static int32_t dq[N];
static int8_t x[N];
static int32_t Ai[N];
static uint64_t rs;
static inline uint64_t rnd(void){ uint64_t z=(rs+=0x9E3779B97F4A7C15ULL); z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31);}
static int64_t Ecur, bestE; static int8_t bestx[N];
static int64_t energy_of(const int8_t*xs){ int64_t e=0; for(int i=0;i<N;i++){ int32_t s=0; const int16_t*r=A[i]; for(int j=0;j<N;j++) s+=(int32_t)r[j]*xs[j]; e+=(int64_t)xs[i]*s;} return e;}
static void recompute(void){ for(int i=0;i<N;i++){ int32_t s=0; const int16_t*r=A[i]; for(int j=0;j<N;j++) s+=(int32_t)r[j]*x[j]; dq[i]=-x[i]*s+Ai[i]; } Ecur=energy_of(x); }
static void savebest(void){ FILE*f=fopen("best.txt","w"); for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}
static inline void flip(int i){ Ecur+=4*(int64_t)dq[i]; int xi=x[i]; x[i]=-xi; int32_t k=2*xi; int32_t old=dq[i];
  const int16_t*r=A[i]; for(int j=0;j<N;j++) dq[j]+=k*x[j]*r[j]; dq[i]=-old; }
static void record(void){ if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,N); savebest(); }}

int main(int argc,char**argv){
  for(int d=1;d<=N;d++){int L=N/d;for(int k=1;k<=L;k++){int i=k*d-1;for(int l=k;l<=L;l++){int w=L-l+1;int j=l*d-1;A[i][j]+=w;if(i!=j)A[j][i]+=w;}}}
  for(int i=0;i<N;i++) Ai[i]=A[i][i];
  uint64_t seed=argc>1?strtoull(argv[1],0,10):1;
  long iters=argc>2?atol(argv[2]):10000000;
  int tmin=argc>3?atoi(argv[3]):8;
  int tmax=argc>4?atoi(argv[4]):20;
  long stag=argc>5?atol(argv[5]):20000;
  int pert=argc>6?atoi(argv[6]):8;
  rs=seed*2654435761ULL+7;
  bestE=INT64_MAX;
  for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1;
  recompute();
  int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
  int64_t curBest=Ecur; record();
  long lastImp=0;
  for(long it=1;it<=iters;it++){
    int bi=-1; int32_t bv=0;
    for(int i=0;i<N;i++){
      if(tabu[i]>=it && Ecur+4*(int64_t)dq[i]>=curBest) continue;
      if(bi<0||dq[i]<bv){bv=dq[i];bi=i;}
    }
    if(bi<0){ for(int i=0;i<N;i++) tabu[i]=0; continue; }
    flip(bi); tabu[bi]=it+tmin+(int)(rnd()%(tmax-tmin+1));
    if(Ecur<curBest){ curBest=Ecur; lastImp=it; record();
      if(Ecur<=bestE) {printf("it%ld E=%ld\n",it,(long)bestE); fflush(stdout);} }
    if(it-lastImp>stag){
      // restart from best with perturbation
      memcpy(x,bestx,N); int kk=pert+rnd()%pert; for(int t=0;t<kk;t++) x[rnd()%N]*=-1;
      recompute(); for(int i=0;i<N;i++) tabu[i]=0; curBest=Ecur; lastImp=it;
    }
  }
  printf("BEST %ld check %ld\n",(long)bestE,(long)energy_of(bestx));
  return 0;
}
