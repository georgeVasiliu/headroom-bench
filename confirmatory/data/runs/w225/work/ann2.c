#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int L[N+1], off[N+1], Ai[N+1];
static long long *S;
static int x[N+1], bestx[N+1];
static int ndiv[N+1], divs[N+1][32];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double u01(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static long long energy(int*xv){ long long e=0; for(int d=1;d<=N;d++){ long long s=0; for(int i=d;i<=N;i+=d){ s+=xv[i]; e+=s*s; } } return e; }
static void build_S(int*xv){
  for(int d=1;d<=N;d++){ long long run=0; for(int m=1;m<=L[d];m++){ run+=xv[m*d]; S[off[d]+m-1]=run; } }
}
static long long bestE;
static const char*outf;
static void save(void){
  FILE*f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  fprintf(stderr,"best E=%lld score=%lld\n",bestE,1000000000LL/bestE); fflush(stderr);
}
static long long ci(int i){ int nd=ndiv[i]; int*dv=divs[i]; long long c=0;
  for(int t=0;t<nd;t++){ int d=dv[t]; long long*sp=S+off[d]; int st=i/d,Ld=L[d]; for(int m=st;m<=Ld;m++) c+=sp[m-1]; } return c; }
static void flip(int i){ int nd=ndiv[i]; int*dv=divs[i]; int dlt=-2*x[i]; x[i]=-x[i];
  for(int t=0;t<nd;t++){ int d=dv[t]; long long*sp=S+off[d]; int st=i/d,Ld=L[d]; for(int m=st;m<=Ld;m++) sp[m-1]+=dlt; } }
int main(int argc,char**argv){
  const char*init=argv[1]; outf=argv[2];
  double TL=atof(argv[3]); int seed=atoi(argv[4]); double T0=atof(argv[5]), T1=atof(argv[6]); double cycles=atof(argv[7]);
  rs^=(unsigned long long)seed*0x9E3779B97F4A7C15ULL; for(int i=0;i<10;i++) rnd();
  for(int d=1;d<=N;d++) L[d]=N/d;
  off[1]=0; for(int d=1;d<N;d++) off[d+1]=off[d]+L[d];
  S=malloc(sizeof(long long)*(off[N]+L[N]));
  for(int i=1;i<=N;i++){ ndiv[i]=0; for(int d=1;d*d<=i;d++) if(i%d==0){ divs[i][ndiv[i]++]=d; if(d*d!=i) divs[i][ndiv[i]++]=i/d; } }
  for(int i=1;i<=N;i++){ int s=0; for(int t=0;t<ndiv[i];t++){ int d=divs[i][t]; s+=L[d]-i/d+1; } Ai[i]=s; }
  { FILE*f=fopen(init,"r"); int c,k=0; while((c=fgetc(f))!=EOF){ if(c=='+'){ x[++k]=1; } else if(c=='-'){ x[++k]=-1; } } fclose(f); if(k!=N){ fprintf(stderr,"bad init %d\n",k); return 1; } }
  build_S(x);
  long long E=energy(x);
  memcpy(bestx,x,sizeof(x)); bestE=E; save();
  double tstart=now(); long long iter=0;
  while(1){
    double el=now()-tstart; if(el>TL) break;
    double fr=el/TL*cycles; fr-=floor(fr);
    double T=T0*pow(T1/T0, fr);
    int i=1+(int)(rnd()%N);
    long long c=ci(i);
    long long dE=4*( (long long)Ai[i] - (long long)x[i]*c );
    if(dE<=0 || u01()<exp(-(double)dE/T)){
      flip(i); E+=dE;
      if(E<bestE){ long long ee=energy(x); if(ee!=E) E=ee; if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(); } }
    }
    iter++;
  }
  // greedy polish from best
  memcpy(x,bestx,sizeof(x)); build_S(x); E=bestE;
  int improved=1;
  while(improved){ improved=0;
    for(int i=1;i<=N;i++){ long long c=ci(i); if(x[i]*c>0){ flip(i); E-=4*(long long)x[i]*c; improved=1; } }
  }
  long long ee=energy(x);
  if(ee<bestE){ bestE=ee; memcpy(bestx,x,sizeof(x)); save(); }
  fprintf(stderr,"final E=%lld bestE=%lld iters=%lld rate=%.2fM/s\n",ee,bestE,iter,iter/(now()-tstart)/1e6);
  save();
  return 0;
}
