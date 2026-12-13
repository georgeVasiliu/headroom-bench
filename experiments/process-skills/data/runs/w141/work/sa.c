#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1];
static int *S; static int off[N+2]; static int Ld[N+2];
static int *dv; static int dvoff[N+2]; static int *dk;
static int divs[N+2][26]; static int ndiv[N+2];
static long long E;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline double urand(){ return (xr()>>11)*(1.0/9007199254740992.0); }

static void build(){
  int tot=0;
  for(int d=1;d<=N;d++){ Ld[d]=N/d; off[d]=tot; tot+=Ld[d]+1; }
  S=malloc(sizeof(int)*tot);
  for(int v=1;v<=N;v++){ ndiv[v]=0; for(int d=1;d*d<=v;d++) if(v%d==0){ divs[v][ndiv[v]++]=d; if(d!=v/d) divs[v][ndiv[v]++]=v/d; } }
}
static void recompute(){
  E=0;
  for(int d=1;d<=N;d++){ int t=0; int *s=S+off[d]; s[0]=0;
    for(int m=1;m<=Ld[d];m++){ t+=x[d*m]; s[m]=t; E+=(long long)t*t; } }
}
// returns delta, applies flip
static inline long long flip(int p){
  int v=p; // 1-indexed position p (we pass 1..N)
  int xp=x[p];
  long long delta=0;
  for(int i=0;i<ndiv[v];i++){ int d=divs[v][i]; int k=v/d; int L=Ld[d]; int *s=S+off[d];
    int ts=0; for(int m=k;m<=L;m++) ts+=s[m];
    delta += -4LL*xp*ts + 4LL*(L-k+1);
  }
  for(int i=0;i<ndiv[v];i++){ int d=divs[v][i]; int k=v/d; int L=Ld[d]; int *s=S+off[d];
    int sub=2*xp; for(int m=k;m<=L;m++) s[m]-=sub; }
  x[p]=-xp; E+=delta; return delta;
}
static double bestE=1e18; static int bestx[N+1];
static void sa(double T0,double T1,long long iters,int restart){
  // init
  for(int i=1;i<=N;i++) x[i] = (urand()<0.5)?1:-1;
  recompute();
  double best=1e18;
  double lr = log(T1/T0);
  for(long long it=0; it<iters; it++){
    double T = T0*exp(lr*(double)it/(double)iters);
    int p = 1 + (int)(urand()*N); if(p>N)p=N;
    int xp=x[p];
    // compute delta without applying
    long long delta=0; int v=p;
    for(int i=0;i<ndiv[v];i++){ int d=divs[v][i]; int k=v/d; int L=Ld[d]; int *s=S+off[d];
      int ts=0; for(int m=k;m<=L;m++) ts+=s[m];
      delta += -4LL*xp*ts + 4LL*(L-k+1); }
    if(delta<=0 || urand()<exp(-(double)delta/T)){ flip(p); }
    if(E<best){ best=E; }
  }
  // greedy descent
  int improved=1;
  while(improved){ improved=0;
    for(int p=1;p<=N;p++){ long long before=E; long long d=flip(p); if(d<0) improved=1; else flip(p); }
  }
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); }
  fprintf(stderr,"restart %d E=%lld best=%lld\n",restart,E,(long long)bestE);
}
int main(int argc,char**argv){
  build();
  int nres = argc>1?atoi(argv[1]):3;
  long long iters = argc>2?atoll(argv[2]):2000000;
  double T0 = argc>3?atof(argv[3]):2000.0;
  double T1 = argc>4?atof(argv[4]):0.5;
  rngs ^= (unsigned long long)(argc>5?atoll(argv[5]):12345)*2654435761ULL;
  for(int r=0;r<nres;r++) sa(T0,T1,iters,r);
  FILE*f=fopen("best_sa.txt","w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  printf("BEST %lld\n",(long long)bestE);
  return 0;
}
