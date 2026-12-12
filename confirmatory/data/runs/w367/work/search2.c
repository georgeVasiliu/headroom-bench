#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include <time.h>

#define MAXN 256
#define OFF 256
static int n = 178;
static signed char a[MAXN];
static signed char ap[2*MAXN+8];   /* padded */
static int c[MAXN];
static long long E;
static signed char besta[MAXN];
static long long bestE = LLONG_MAX;
static const char *outpath = "/work/best.txt";

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(xr()%(unsigned long long)m); }
static inline double urand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void syncpad(void){ memset(ap,0,sizeof(ap)); for(int i=0;i<n;i++) ap[OFF+i]=a[i]; }

static void full_eval(void){
  for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; c[k]=s; }
  long long e=0; for(int k=1;k<n;k++) e+=(long long)c[k]*c[k]; E=e;
  syncpad();
}

static inline int calcDE(int i){
  int ai=ap[OFF+i];
  const signed char *p1=ap+OFF+i+1, *p2=ap+OFF+i-1;
  int d=0;
  for(int k=1;k<n;k++){
    int nc = c[k] - 2*ai*(p1[k]+p2[-k]);
    d += nc*nc - c[k]*c[k];
  }
  return d;
}

static inline void applyFlip(int i,int dE){
  int ai=ap[OFF+i];
  const signed char *p1=ap+OFF+i+1, *p2=ap+OFF+i-1;
  for(int k=1;k<n;k++) c[k] -= 2*ai*(p1[k]+p2[-k]);
  a[i]=-ai; ap[OFF+i]=-ai; E+=dE;
}

static void saveBest(void){
  FILE *f=fopen(outpath,"w"); if(!f) return;
  for(int i=0;i<n;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline void offerBest(void){
  if(E<bestE){ bestE=E; memcpy(besta,a,n); saveBest();
    fprintf(stderr,"BEST E=%lld\n",bestE); fflush(stderr); }
}

/* SA with temperature cycles; keeps incumbent across cycles */
static void sa_cycles(double tlimit,double T0,double T1,long cycle){
  for(int i=0;i<n;i++) a[i]=(xr()&1)?1:-1;
  full_eval(); offerBest();
  long it=0;
  while(now()<tlimit){
    double T=T0;
    double lnr=log(T1/T0);
    for(long j=0;j<cycle;j++){
      if((j&1023)==0) T=T0*exp(lnr*(double)j/(double)cycle);
      int i=rndi(n);
      int d=calcDE(i);
      if(d<=0 || urand()<exp(-(double)d/T)){
        applyFlip(i,d); offerBest();
      }
    }
    it++;

    /* occasionally restart from best with small perturbation if stagnating: keep simple */
  }
}

int main(int argc,char**argv){
  double total = argc>1? atof(argv[1]) : 60.0;
  rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
  if(rs==0) rs=1234567;
  double T0 = argc>3? atof(argv[3]) : 60.0;
  double T1 = argc>4? atof(argv[4]) : 0.5;
  long cycle = argc>5? atol(argv[5]) : 200000;
  if(argc>6) outpath = argv[6];
  double t0=now();
  sa_cycles(t0+total,T0,T1,cycle);
  fprintf(stderr,"FINAL best E=%lld\n",bestE);
  printf("%lld\n",bestE);
  return 0;
}
