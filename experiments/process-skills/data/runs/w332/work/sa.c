#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
static int N=650;
static int *c; static long long C0;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(void){return (rnd()>>11)*(1.0/9007199254740992.0);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}

static long long energy(int*x){
  long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){t+=x[i-1];E+=t*t;} }
  return E;
}
int bestE=1<<30; int bestx[650];
static void savebest(void){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void fields(int*x,int*F){ for(int i=0;i<N;i++){long long s=0; const int*ci=c+i*N; for(int j=0;j<N;j++) s+=ci[j]*(long long)x[j]; F[i]=(int)s;} }
static long long tote(int*x,int*F){ long long s=0; for(int i=0;i<N;i++) s+=(long long)x[i]*F[i]; return C0+s; }

int main(int argc,char**argv){
  double timelimit = argc>1?atof(argv[1]):10.0;
  double thi = argc>2?atof(argv[2]):20000.0;
  double tlo = argc>3?atof(argv[3]):0.3;
  int sweeps = argc>4?atoi(argv[4]):4000;
  unsigned long long seed = argc>5?strtoull(argv[5],0,10):12345;
  rs = seed*2654435761ULL+88172645463325252ULL; if(!rs) rs=12345;
  c=malloc(sizeof(int)*N*N);
  memset(c,0,sizeof(int)*N*N);
  for(int d=1;d<=N;d++){
    int n=N/d;
    for(int i=d;i<=N;i+=d) for(int j=d;j<=N;j+=d){
      int mx = i>j?i:j;
      c[(i-1)*N+(j-1)] += n - mx/d + 1;
    }
  }
  for(int i=0;i<N;i++) c[i*N+i]=0;
  C0=0; for(int d=1;d<=N;d++){long long n=N/d; C0+=n*(n+1)/2;}
  int x[650],F[650],xt[650],Ft[650];
  // init: phi rotation
  double phi=(sqrt(5.0)-1)/2;
  for(int i=1;i<=N;i++){ double f=i*phi; f-=floor(f); x[i-1]= f<0.5?1:-1; }
  long long E=energy(x);
  memcpy(bestx,x,sizeof(x)); bestE=E; savebest();
  printf("init phi E=%lld\n",E); fflush(stdout);
  double t0=now();
  long long round=0;
  while(now()-t0<timelimit){
    round++;
    // start
    if(round==1){ memcpy(x,bestx,sizeof(x)); }
    else {
      memcpy(x,bestx,sizeof(x));
      int P = 3 + (int)(rndd()* (round%5==0? 60.0:15.0));
      for(int k=0;k<P;k++){ int i=rnd()%N; x[i]=-x[i]; }
    }
    fields(x,F); E=tote(x,F);
    double tstart=now();
    for(int s=0;s<sweeps;s++){
      double frac=(double)s/sweeps;
      double T=thi*pow(tlo/thi,frac);
      double invT=1.0/T;
      for(int k=0;k<N;k++){
        int i=rnd()%N;
        int dE = -4*x[i]*F[i];
        if(dE>0 && rndd()>=exp(-dE*invT)) continue;
        int xi=x[i];
        const int*ci=c+i*N;
        for(int j=0;j<N;j++) F[j]-=2*xi*ci[j];
        x[i]=-xi; E+=dE;
      }
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(); }
    }
    // greedy descent
    int improved=1;
    while(improved){ improved=0;
      for(int i=0;i<N;i++){ int dE=-4*x[i]*F[i]; if(dE<0){ int xi=x[i]; const int*ci=c+i*N; for(int j=0;j<N;j++) F[j]-=2*xi*ci[j]; x[i]=-xi; E+=dE; improved=1; } }
    }
    long long Ed=energy(x);
    if(Ed!=E){ printf("MISMATCH %lld %lld\n",Ed,E); }
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(); printf("round %lld E=%lld t=%.1f\n",round,E,now()-t0); fflush(stdout);}
  }
  printf("FINAL bestE=%lld direct=%lld rounds=%lld time=%.1f\n",bestE,energy(bestx),round,now()-t0);
  return 0;
}
