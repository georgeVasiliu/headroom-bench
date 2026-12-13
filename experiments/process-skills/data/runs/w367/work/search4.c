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
static signed char ap[1024];
static int c[MAXN];
static long long E;
static signed char besta[MAXN];
static long long bestE = LLONG_MAX;
static const char *outpath = "/work/best.txt";
static unsigned long long rs;
static long long moves=0;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(xr()%(unsigned long long)m); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void syncpad(void){ memset(ap,0,sizeof(ap)); for(int i=0;i<n;i++) ap[OFF+i]=a[i]; }
static void full_eval(void){
  for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; c[k]=s; }
  long long e=0; for(int k=1;k<n;k++) e+=(long long)c[k]*c[k]; E=e; syncpad();
}
static inline int calcDE(int i){
  int ai=ap[OFF+i];
  const signed char *p1=ap+OFF+i, *p2=ap+OFF+i;
  int d=0;
  for(int k=1;k<n;k++){ int nc=c[k]-2*ai*(p1[k]+p2[-k]); d+=nc*nc-c[k]*c[k]; }
  return d;
}
static inline void applyFlip(int i,int dE){
  int ai=ap[OFF+i];
  const signed char *p1=ap+OFF+i, *p2=ap+OFF+i;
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
static void randinit(void){ for(int i=0;i<n;i++) a[i]=(xr()&1)?1:-1; full_eval(); }

/* ---------------- LAHC ---------------- */
static void lahc(double tlimit,int L,int restartOnStag){
  static long long hist[2000000];
  if(L>2000000) L=2000000;
  randinit(); offerBest();
  for(int i=0;i<L;i++) hist[i]=E;
  long long v=0; long long lastImp=0;
  while(now()<tlimit){
    int i=rndi(n); int d=calcDE(i);
    long long En=E+d;
    long long h=hist[v%L];
    if(En<=E || En<=h){
      applyFlip(i,d);
      if(E<bestE){ offerBest(); lastImp=v; }
    }
    hist[v%L]=E;
    v++; moves++;
    if(restartOnStag && v-lastImp> (long long)restartOnStag){
      /* restart from best with perturbation */
      memcpy(a,besta,n);
      int k=2+rndi(6);
      for(int t=0;t<k;t++){ int j=rndi(n); a[j]=-a[j]; }
      full_eval();
      for(int q=0;q<L;q++) hist[q]=E;
      lastImp=v;
    }
  }
}

/* ---------------- Tabu with restarts ---------------- */
static void tabu(double tlimit,int tenureBase,int stag,int pert){
  static int tabuUntil[MAXN];
  randinit(); offerBest();
  for(int i=0;i<n;i++) tabuUntil[i]=0;
  long it=0; long lastImp=0;
  while(now()<tlimit){
    it++;
    int bi=-1,bd=INT_MAX,ties=0;
    long long curE=E;
    for(int i=0;i<n;i++){
      int d=calcDE(i);
      if(tabuUntil[i]>it && !(curE+d<bestE)) continue;
      if(d<bd){ bd=d; bi=i; ties=1; }
      else if(d==bd){ ties++; if(rndi(ties)==0) bi=i; }
    }
    if(bi<0){ for(int i=0;i<n;i++) tabuUntil[i]=0; continue; }
    applyFlip(bi,bd); moves++;
    tabuUntil[bi]=it+tenureBase/2+rndi(tenureBase+1);
    if(E<bestE){ offerBest(); lastImp=it; }
    if(stag && it-lastImp>stag){
      memcpy(a,besta,n);
      int k=1+rndi(pert);
      for(int t=0;t<k;t++){ int j=rndi(n); a[j]=-a[j]; }
      full_eval();
      for(int i=0;i<n;i++) tabuUntil[i]=0;
      lastImp=it;
    }
  }
}

int main(int argc,char**argv){
  double total = argc>1? atof(argv[1]) : 60.0;
  rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
  if(rs==0) rs=1234567;
  int mode = argc>3? atoi(argv[3]) : 0;
  if(argc>7) outpath = argv[7];
  double tstart=now(), tlimit=tstart+total;
  if(mode==0){
    int L = argc>4? atoi(argv[4]) : 5000;
    int rst = argc>5? atoi(argv[5]) : 0;
    lahc(tlimit,L,rst);
  } else {
    int ten = argc>4? atoi(argv[4]) : 40;
    int stag = argc>5? atoi(argv[5]) : 20000;
    int pert = argc>6? atoi(argv[6]) : 6;
    tabu(tlimit,ten,stag,pert);
  }
  fprintf(stderr,"FINAL best E=%lld moves=%lld\n",bestE,moves);
  printf("%lld\n",bestE);
  return 0;
}
