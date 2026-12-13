#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 650
static int16_t A[N][N];
static int32_t y[N];
static int8_t x[N];
static int32_t Ai[N];

static uint64_t rng_state;
static inline uint64_t rnd(void){ uint64_t z=(rng_state+=0x9E3779B97F4A7C15ULL); z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31);}
static inline double rnd01(void){ return (rnd()>>11)*(1.0/9007199254740992.0);}

static int32_t Ecur;

static void recompute(void){
  for(int i=0;i<N;i++){ int32_t s=0; const int16_t*r=A[i]; for(int j=0;j<N;j++) s+=(int32_t)r[j]*x[j]; y[i]=s; }
  int64_t e=0; for(int i=0;i<N;i++) e+=(int64_t)x[i]*y[i]; Ecur=(int32_t)e;
}
static int64_t energy_of(const int8_t*xs){
  int64_t e=0;
  for(int i=0;i<N;i++){ int32_t s=0; const int16_t*r=A[i]; for(int j=0;j<N;j++) s+=(int32_t)r[j]*xs[j]; e+=(int64_t)xs[i]*s; }
  return e;
}
static void flip(int i){
  int32_t dq = -x[i]*y[i] + Ai[i];
  Ecur += 4*dq;
  int xi=x[i]; x[i]=-xi;
  int32_t c=-2*xi;
  int32_t *yy=y; const int16_t*r=A[i];
  for(int j=0;j<N;j++) yy[j]+=c*r[j];
}

int main(int argc,char**argv){
  for(int d=1;d<=N;d++){ int L=N/d;
    for(int k=1;k<=L;k++){ int i=k*d-1;
      for(int l=k;l<=L;l++){ int w=L-l+1; int j=l*d-1;
        A[i][j]+=w; if(i!=j) A[j][i]+=w; }}}
  for(int i=0;i<N;i++) Ai[i]=A[i][i];

  uint64_t seed = argc>1?strtoull(argv[1],0,10):12345;
  long total_steps = argc>2?atol(argv[2]):2000000;
  double T0 = argc>3?atof(argv[3]):20000.0;
  double T1 = argc>4?atof(argv[4]):0.5;
  int nrest = argc>5?atoi(argv[5]):10;
  rng_state=seed*2654435761ULL+1;

  int64_t bestE=INT64_MAX; int8_t bestx[N];
  long stepsPerRest = total_steps/nrest;
  int nlev=80;
  for(int r=0;r<nrest;r++){
    for(int i=0;i<N;i++) x[i]= (rnd()&1)?1:-1;
    recompute();
    long per = stepsPerRest/nlev;
    for(int lev=0;lev<nlev;lev++){
      double T = T0*pow(T1/T0, (double)lev/(nlev-1));
      for(long s=0;s<per;s++){
        int i=rnd()%N;
        int32_t dq = -x[i]*y[i] + Ai[i];
        if(dq>0){
          double p=exp(-4.0*dq/T);
          if(rnd01()>=p) continue;
        }
        flip(i);
      }
    }
    // steepest descent
    int improved=1;
    while(improved){ improved=0;
      int bi=-1; int32_t bq=0;
      for(int i=0;i<N;i++){ int32_t dq=-x[i]*y[i]+Ai[i]; if(dq<bq){bq=dq;bi=i;} }
      if(bi>=0 && bq<0){ flip(bi); improved=1; }
    }
    if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,N);
      printf("restart %d E=%d\n",r,(int)bestE); fflush(stdout);
      FILE*f=fopen("best.txt","w"); for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    }
  }
  printf("BEST %ld  check %ld\n",(long)bestE,(long)energy_of(bestx));
  return 0;
}
