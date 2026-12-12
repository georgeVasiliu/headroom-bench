#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int x[N+1];
static int L[N+1], off[N+1];
static int *T; /* flattened prefix sums */
static long long E;
static int ndiv[N+1], *divs[N+1];

static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void setup(){
  int tot=0;
  for(int d=1;d<=N;d++){ L[d]=N/d; off[d]=tot; tot+=L[d]; }
  T=malloc(sizeof(int)*tot);
  for(int j=1;j<=N;j++){
    ndiv[j]=0;
    for(int d=1;d<=j;d++) if(j%d==0) ndiv[j]++;
    divs[j]=malloc(sizeof(int)*ndiv[j]);
    int c=0;
    for(int d=1;d<=j;d++) if(j%d==0) divs[j][c++]=d;
  }
}
static void buildT(){
  for(int d=1;d<=N;d++){ int t=0; for(int m=1;m<=L[d];m++){ t+=x[m*d]; T[off[d]+m-1]=t; } }
  E=0; for(int d=1;d<=N;d++) for(int m=0;m<L[d];m++) E+=(long long)T[off[d]+m]*T[off[d]+m];
}
static long long delta(int j){
  int deltaT=-2*x[j]; long long sumT=0; long long cnt=0;
  for(int q=0;q<ndiv[j];q++){
    int d=divs[j][q], k=j/d;
    int *t=T+off[d];
    for(int m=k;m<=L[d];m++) sumT+=t[m-1];
    cnt+=L[d]-k+1;
  }
  return 2LL*deltaT*sumT + (long long)deltaT*deltaT*cnt;
}
static void apply(int j){
  int deltaT=-2*x[j];
  for(int q=0;q<ndiv[j];q++){
    int d=divs[j][q], k=j/d;
    int *t=T+off[d];
    for(int m=k;m<=L[d];m++) t[m-1]+=deltaT;
  }
  x[j]=-x[j];
}
static void flipdo(int j){ long long dE=delta(j); apply(j); E+=dE; }

int main(int argc,char**argv){
  long long iters = atoll(argv[1]);
  rs = strtoull(argv[2],0,10)*2654435761ULL+12345; if(!rs) rs=88172645463325252ULL;
  const char*outf=argv[3];
  setup();
  /* init: thue-morse */
  for(int i=1;i<=N;i++){ int s=0,t=i; while(t){s^=t&1;t>>=1;} x[i]= s? -1:1; }
  buildT();
  long long best=E;
  char bestx[N+2];
  for(int i=1;i<=N;i++) bestx[i]= x[i]>0?'+':'-';
  double T0=6.0, T1=0.02;
  for(long long it=0; it<iters; it++){
    double temp = T0*pow(T1/T0, (double)it/(double)iters);
    int j = 1 + (int)(rnd()%N);
    long long dE = delta(j);
    if(dE<=0 || urand() < exp(-(double)dE/temp)){
      apply(j); E+=dE;
      if(E<best){ best=E; for(int i=1;i<=N;i++) bestx[i]= x[i]>0?'+':'-'; }
    }
  }
  FILE*f=fopen(outf,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i],f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"best=%lld\n",best);
  return 0;
}
