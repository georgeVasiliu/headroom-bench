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
static signed char ap[2*MAXN+8];
static int c[MAXN];
static long long E;
static signed char besta[MAXN];
static long long bestE = LLONG_MAX;
static const char *outpath = "/work/best.txt";
static unsigned long long rs;
static long long moves=0;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(xr()%(unsigned long long)m); }
static inline double urand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void syncpad(void){ memset(ap,0,sizeof(ap)); for(int i=0;i<n;i++) ap[OFF+i]=a[i]; }
static void full_eval(void){
  for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; c[k]=s; }
  long long e=0; for(int k=1;k<n;k++) e+=(long long)c[k]*c[k]; E=e; syncpad();
}
static inline int calcDE(int i){
  int ai=ap[OFF+i];
  const signed char *p1=ap+OFF+i+1, *p2=ap+OFF+i-1;
  int d=0;
  for(int k=1;k<n;k++){ int nc=c[k]-2*ai*(p1[k]+p2[-k]); d+=nc*nc-c[k]*c[k]; }
  return d;
}
static inline void applyFlip(int i,int dE){
  int ai=ap[OFF+i];
  const signed char *p1=ap+OFF+i+1, *p2=ap+OFF+i-1;
  for(int k=1;k<n;k++) c[k]-=2*ai*(p1[k]+p2[-k]);
  a[i]=-ai; ap[OFF+i]=-ai; E+=dE;
}
static void saveBest(void){
  FILE *f=fopen(outpath,"w"); if(!f) return;
  for(int i=0;i<n;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline void offerBest(void){
  if(E<bestE){ bestE=E; memcpy(besta,a,n); saveBest();
    fprintf(stderr,"BEST E=%lld moves=%lld\n",bestE,moves); fflush(stderr); }
}

/* one anneal, time-based geometric cooling */
static void anneal(double t0,double t1,double T0,double T1,int frombest){
  if(frombest && bestE<LLONG_MAX){
    memcpy(a,besta,n);
    /* perturb */
    int k=1+rndi(4);
    for(int t=0;t<k;t++){ int i=rndi(n); a[i]=-a[i]; }
    full_eval();
  } else {
    for(int i=0;i<n;i++) a[i]=(xr()&1)?1:-1;
    full_eval();
  }
  offerBest();
  double lnr=log(T1/T0);
  long long cnt=0;
  for(;;){
    if((cnt&1023)==0){
      double el=now();
      if(el>=t1) break;
      double f=(el-t0)/(t1-t0);
      double T=T0*exp(lnr*f);
      /* inner batch of 1024 moves at this T */
      for(int b=0;b<1024;b++){
        int i=rndi(n); int d=calcDE(i);
        if(d<=0 || urand()<exp(-(double)d/T)){ applyFlip(i,d); offerBest(); }
      }
      cnt+=1024; moves+=1024;
    }
  }
}

int main(int argc,char**argv){
  double total = argc>1? atof(argv[1]) : 60.0;
  rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
  if(rs==0) rs=1234567;
  double T0 = argc>3? atof(argv[3]) : 300.0;
  double T1 = argc>4? atof(argv[4]) : 1.0;
  int nann = argc>5? atoi(argv[5]) : 1;
  if(argc>6) outpath = argv[6];
  double tstart=now(), tlimit=tstart+total;
  double per=total/nann;
  for(int r=0;r<nann;r++){
    double s0=tstart+r*per, s1=s0+per;
    if(s1>tlimit) s1=tlimit;
    anneal(s0,s1,T0,T1,0);
    fprintf(stderr,"anneal %d done E=%lld best=%lld moves=%lld\n",r,E,bestE,moves);
  }
  printf("%lld\n",bestE);
  return 0;
}
