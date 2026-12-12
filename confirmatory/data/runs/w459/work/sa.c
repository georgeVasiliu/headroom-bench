#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 178
static int Abuf[4*N+64];
static int *a = Abuf + N + 16;
static long long C[N];
static long long E;

static uint64_t rs;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double ur(void){ return (xr()>>11)*(1.0/9007199254740992.0); }

#define TB 8001
static double et[TB];
static void initTab(void){ for(int i=0;i<TB;i++) et[i]=exp(-i*0.0025); }

static long long bestE;
static int bestA[N+1];
static const char *outpath;

static double now(void){
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static void computeAll(void){
  E=0;
  for(int k=1;k<N;k++){
    long long c=0;
    for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k];
    C[k]=c; E+=c*c;
  }
}

static inline long long deltaFlip(int j){
  long long d=0; int aj=a[j];
  const int *p=a+j;
  for(int k=1;k<N;k++){ int s=p[k]+p[-k]; d += (long long)s*(s - aj*C[k]); }
  return 4*d;
}

static inline void applyFlip(int j){
  int aj=a[j];
  const int *p=a+j;
  for(int k=1;k<N;k++) C[k] -= 2*aj*(p[k]+p[-k]);
  a[j]=-aj;
}

static void saveBest(void){
  char buf[N+2]; buf[N]='\n'; buf[N+1]=0;
  for(int i=1;i<=N;i++) buf[i-1] = a[i]>0?'+':'-';
  FILE *f=fopen(outpath,"w"); if(f){ fputs(buf,f); fclose(f); }
}

static void checkBest(void){
  if(E<bestE){
    bestE=E;
    for(int i=1;i<=N;i++) bestA[i]=a[i];
    saveBest();
    fprintf(stderr,"new best E=%lld  F=%.4f  score=%lld\n",E,(double)(N*N)/(2.0*E),(long long)(1000000.0*N*N/(2.0*E)));
  }
}

static void randSeq(void){
  memset(Abuf,0,sizeof Abuf);
  for(int i=1;i<=N;i++) a[i] = (xr()&1)?1:-1;
}

static void skewSeq(void){
  memset(Abuf,0,sizeof Abuf);
  for(int i=1;i<=N/2;i++){
    int v = (xr()&1)?1:-1;
    int i2 = N+1-i;
    if(i%2==1){ a[i]=v; a[i2]=v; } else { a[i]=v; a[i2]=-v; }
  }
}

static void loadSeq(const char *p){
  FILE *f=fopen(p,"r"); if(!f){ fprintf(stderr,"cannot open %s\n",p); exit(1);} 
  int c, i=1;
  memset(Abuf,0,sizeof Abuf);
  while((c=fgetc(f))!=EOF){ if(c=='+') a[i++]=1; else if(c=='-') a[i++]=-1; if(i>N) break; }
  fclose(f);
}

int main(int argc,char**argv){
  /* args: mode seed seconds outpath [seedfile] [T0] [Tf] */
  int mode = atoi(argv[1]);
  rs = 0x9E3779B97F4A7C15ULL * (uint64_t)(atoi(argv[2])+1) + 12345;
  for(int i=0;i<20;i++) xr();
  double limit = atof(argv[3]);
  outpath = argv[4];
  initTab();
  bestE = (long long)4e18;
  double t0 = now();

  double T0 = (argc>6)? atof(argv[6]) : 20.0;
  double Tf = (argc>7)? atof(argv[7]) : 0.05;

  if(mode==2){ loadSeq(argv[5]); computeAll(); }
  else if(mode==3){ skewSeq(); computeAll(); }
  else { randSeq(); computeAll(); }

  long long iters=0;
  int restart=0;
  while(1){
    double T=T0;
    /* steps per cooling run */
    long long steps = (argc>8)? atoll(argv[8]) : 200000;
    double cool = pow(Tf/T0, 1.0/(double)steps);
    for(long long s=0;s<steps;s++){
      int j;
      if(mode==3){
        /* paired flip (skew-symmetric) */
        j = 1 + (int)(xr()% (N/2));
        int j2 = N+1-j;
        long long d1 = deltaFlip(j); applyFlip(j);
        long long d2 = deltaFlip(j2); 
        long long d = d1+d2;
        int acc;
        if(d<=0) acc=1;
        else { double x=(double)d/T; acc = (x<20.0) && (ur()<et[(int)(x*400.0)]); }
        if(acc){ applyFlip(j2); E += d; }
        else { applyFlip(j); }
      } else {
        j = 1 + (int)(xr()%N);
        long long d = deltaFlip(j);
        int acc;
        if(d<=0) acc=1;
        else { double x=(double)d/T; acc = (x<20.0) && (ur()<et[(int)(x*400.0)]); }
        if(acc){ applyFlip(j); E += d; }
      }
      iters++;
      if(E<bestE) checkBest();
      T*=cool;
      if((s&4095)==0 && now()-t0>limit) goto done;
    }
    restart++;
    if(mode==1||mode==2) { /* perturb from best: flip ~10 random bits */ }
    if(mode!=2 && mode!=1){
      if(ur()<0.5) randSeq(); else skewSeq();
      computeAll();
    } else {
      /* restart from current best with random perturbation */
      memset(Abuf,0,sizeof Abuf);
      for(int i=1;i<=N;i++) a[i]=bestA[i];
      computeAll();
      int fl = 5 + (int)(xr()%20);
      for(int q=0;q<fl;q++){ int j=1+(int)(xr()%N); a[j]=-a[j]; }
      computeAll();
    }
  }
 done:
  fprintf(stderr,"done iters=%lld bestE=%lld restarts=%d\n",iters,bestE,restart);
  return 0;
}
