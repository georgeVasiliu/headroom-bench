#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>

#define N 650
static int16_t A[N][N];
static int32_t y[N];
static int32_t dq[N];
static int8_t x[N];
static int32_t Ai[N];

static uint64_t rs;
static inline uint64_t rnd(void){ uint64_t z=(rs+=0x9E3779B97F4A7C15ULL); z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31);}
static inline double rnd01(void){ return (rnd()>>11)*(1.0/9007199254740992.0);}

static int32_t Ecur;

static void recompute(void){
  for(int i=0;i<N;i++){ int32_t s=0; const int16_t*r=A[i]; for(int j=0;j<N;j++) s+=(int32_t)r[j]*x[j]; y[i]=s; }
  int64_t e=0; for(int i=0;i<N;i++){ e+=(int64_t)x[i]*y[i]; }
  Ecur=(int32_t)e;
  for(int i=0;i<N;i++) dq[i]=-x[i]*y[i]+Ai[i];
}
static int64_t energy_of(const int8_t*xs){
  int64_t e=0;
  for(int i=0;i<N;i++){ int32_t s=0; const int16_t*r=A[i]; for(int j=0;j<N;j++) s+=(int32_t)r[j]*xs[j]; e+=(int64_t)xs[i]*s; }
  return e;
}
static void flip(int i){
  Ecur += 4*dq[i];
  int xi=x[i]; x[i]=-xi;
  int32_t c=-2*xi;
  int32_t *yy=y; const int16_t*r=A[i];
  for(int j=0;j<N;j++) yy[j]+=c*r[j];
  for(int j=0;j<N;j++) dq[j]=-x[j]*yy[j]+Ai[j];
  dq[i]=-dq[i];
}

int main(int argc,char**argv){
  for(int d=1;d<=N;d++){ int L=N/d;
    for(int k=1;k<=L;k++){ int i=k*d-1;
      for(int l=k;l<=L;l++){ int w=L-l+1; int j=l*d-1;
        A[i][j]+=w; if(i!=j) A[j][i]+=w; }}}
  for(int i=0;i<N;i++) Ai[i]=A[i][i];
  uint64_t seed = argc>1?strtoull(argv[1],0,10):1;
  long iters = argc>2?atol(argv[2]):20000000;
  int tenure = argc>3?atoi(argv[3]):15;
  int nrest = argc>4?atoi(argv[4]):10;
  rs=seed*2654435761ULL+7;
  int64_t bestE=INT64_MAX; int8_t bestx[N];
  long per = iters/nrest;
  int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
  for(int r=0;r<nrest;r++){
    if(r==0 || bestE==INT64_MAX){ for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1; }
    else { memcpy(x,bestx,N); int k=5+rnd()%20; for(int t=0;t<k;t++) x[rnd()%N]*=-1; }
    recompute();
    int64_t curBest=Ecur; int8_t curbx[N]; memcpy(curbx,x,N);
    for(int i=0;i<N;i++) tabu[i]=0;
    for(long it=1;it<=per;it++){
      int bi=-1; int32_t bv=0;
      for(int i=0;i<N;i++){
        if(tabu[i]>=it && !(Ecur+4*dq[i] < curBest)) continue;
        if(bi<0 || dq[i]<bv){ bv=dq[i]; bi=i; }
      }
      if(bi<0){ for(int i=0;i<N;i++) tabu[i]=0; continue; }
      flip(bi);
      tabu[bi]=it+tenure+(int)(rnd()%(tenure+1));
      if(Ecur<curBest){ curBest=Ecur; memcpy(curbx,x,N);
        if(curBest<bestE){ bestE=curBest; memcpy(bestx,x,N);
          printf("r%d it%ld E=%ld\n",r,it,(long)bestE); fflush(stdout);
          FILE*f=fopen("best.txt","w"); for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
        }
      }
    }
  }
  printf("BEST %ld check %ld\n",(long)bestE,(long)energy_of(bestx));
  return 0;
}
