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
static inline double rnd01(void){ return (rnd()>>11)*(1.0/9007199254740992.0);}

static int64_t Ecur;
static int64_t bestE; static int8_t bestx[N];

static void recompute(void){
  for(int i=0;i<N;i++){ int32_t s=0; const int16_t*r=A[i]; for(int j=0;j<N;j++) s+=(int32_t)r[j]*x[j]; dq[i]=-x[i]*s+Ai[i]; }
  int64_t e=0;
  for(int i=0;i<N;i++){ int32_t s=0; const int16_t*r=A[i]; for(int j=0;j<N;j++) s+=(int32_t)r[j]*x[j]; e+=(int64_t)x[i]*s; }
  Ecur=e;
}
static int64_t energy_of(const int8_t*xs){
  int64_t e=0;
  for(int i=0;i<N;i++){ int32_t s=0; const int16_t*r=A[i]; for(int j=0;j<N;j++) s+=(int32_t)r[j]*xs[j]; e+=(int64_t)xs[i]*s; }
  return e;
}
static void savebest(void){
  FILE*f=fopen("best.txt","w"); for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static inline void flip(int i){
  Ecur += 4*(int64_t)dq[i];
  int xi=x[i]; x[i]=-xi;
  int32_t k=2*xi;
  int32_t *d=dq; const int16_t*r=A[i]; int32_t old=dq[i];
  for(int j=0;j<N;j++) d[j]+=k*x[j]*r[j];
  dq[i]=-old;
}

int main(int argc,char**argv){
  for(int d=1;d<=N;d++){ int L=N/d;
    for(int k=1;k<=L;k++){ int i=k*d-1;
      for(int l=k;l<=L;l++){ int w=L-l+1; int j=l*d-1;
        A[i][j]+=w; if(i!=j) A[j][i]+=w; }}}
  for(int i=0;i<N;i++) Ai[i]=A[i][i];
  int mode = argc>1?atoi(argv[1]):1;
  uint64_t seed = argc>2?strtoull(argv[2],0,10):1;
  long iters = argc>3?atol(argv[3]):1000000;
  double T0 = argc>4?atof(argv[4]):20000.0;
  double T1 = argc>5?atof(argv[5]):1.0;
  int nlev = argc>6?atoi(argv[6]):100;
  int K = argc>7?atoi(argv[7]):1;
  int nrest = argc>8?atoi(argv[8]):1;
  rs=seed*2654435761ULL+7;
  bestE=INT64_MAX;
  long per=iters/nrest;
  for(int r=0;r<nrest;r++){
    if(r==0){ for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1; }
    else { memcpy(x,bestx,N); int kk=2+rnd()%30; for(int t=0;t<kk;t++) x[rnd()%N]*=-1; }
    recompute();
    long perlev=per/nlev;
    for(int lev=0;lev<nlev;lev++){
      double T=T0*pow(T1/T0,(double)lev/(nlev-1));
      for(long s=0;s<perlev;s++){
        int bi=rnd()%N; int32_t bv=dq[bi];
        for(int t=1;t<K;t++){ int i=rnd()%N; if(dq[i]<bv){bv=dq[i];bi=i;} }
        if(bv>0){ if(rnd01()>=exp(-4.0*bv/T)) continue; }
        flip(bi);
        if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,N); savebest(); printf("r%d lev%d E=%ld\n",r,lev,(long)bestE); fflush(stdout);}
      }
    }
    // descent
    int imp=1;
    while(imp){ imp=0; int bi=-1; int32_t bv=0;
      for(int i=0;i<N;i++) if(dq[i]<bv){bv=dq[i];bi=i;}
      if(bi>=0){ flip(bi); imp=1; }
    }
    if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,N); savebest(); printf("r%d final E=%ld\n",r,(long)bestE); fflush(stdout);}
  }
  printf("BEST %ld check %ld\n",(long)bestE,(long)energy_of(bestx));
  return 0;
}
