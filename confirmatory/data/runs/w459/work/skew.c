#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 178
#define H (N/2)
static int Abuf[4*N+64];
static int *a = Abuf + N + 16;
static long long C[N];
static long long E;

static uint64_t rs;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double ur(void){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline int rnd(int m){ return (int)(xr()%(uint64_t)m); }

#define TB 8001
static double et[TB];
static long long bestE;
static int bestA[N+1];
static const char *outpath;
static double TSTART;
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void computeAll(void){
  E=0;
  for(int k=1;k<N;k++){ long long c=0; for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k]; C[k]=c; E+=c*c; }
}
static void saveBest(void){
  char buf[N+2]; buf[N]='\n'; buf[N+1]=0;
  for(int i=1;i<=N;i++) buf[i-1]= a[i]>0?'+':'-';
  FILE *f=fopen(outpath,"w"); if(f){ fputs(buf,f); fclose(f);} 
}
static void checkBest(void){
  if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) bestA[i]=a[i]; saveBest();
    fprintf(stderr,"E=%lld F=%.4f t=%.1f\n",E,(double)(N*N)/(2.0*E),now()-TSTART); }
}
static void skewSeq(void){
  memset(Abuf,0,sizeof Abuf);
  for(int i=1;i<=H;i++){
    int v=(xr()&1)?1:-1, i2=N+1-i;
    if(i&1){ a[i]=v; a[i2]=-v; } else { a[i]=v; a[i2]=v; }
  }
}
/* combined delta for flipping pair (j, N+1-j); dk stored for odd k */
static int dkbuf[N];
static inline long long pairDelta(int j){
  int j2=N+1-j, aj=a[j], aj2=a[j2];
  int k0=j2-j; if(k0<0) k0=-k0;
  long long dE=0;
  const int *p1=a+j, *p2=a+j2;
  for(int k=1;k<N;k+=2){
    int dk = -2*(aj*(p1[k]+p1[-k]) + aj2*(p2[k]+p2[-k]));
    if(k==k0) dk += 4*aj*aj2;
    dkbuf[k]=dk;
    dE += 2*C[k]*dk + (long long)dk*dk;
  }
  return dE;
}
static inline void pairApply(int j){
  int j2=N+1-j;
  for(int k=1;k<N;k+=2) C[k]+=dkbuf[k];
  a[j]=-a[j]; a[j2]=-a[j2];
}
static void greedy(void){ /* steepest paired descent to local min */
  for(;;){
    long long mn=1LL<<62; int mj=0; long long bestdk[N];
    for(int j=1;j<=H;j++){
      long long d=pairDelta(j);
      if(d<mn){ mn=d; mj=j; memcpy(bestdk,dkbuf,sizeof dkbuf); }
    }
    if(mn>=0) break;
    memcpy(dkbuf,bestdk,sizeof dkbuf);
    pairApply(mj); E+=mn;
    if(E<bestE) checkBest();
  }
}

int main(int argc,char**argv){
  /* args: mode seed seconds out [T0 Tf steps] [seedfile] */
  int mode=atoi(argv[1]);
  rs=0x452821E638D01377ULL*(uint64_t)(atoi(argv[2])+1)+11;
  for(int i=0;i<20;i++) xr();
  double limit=atof(argv[3]); outpath=argv[4];
  double T0=(argc>5)?atof(argv[5]):1000.0;
  double Tf=(argc>6)?atof(argv[6]):5.0;
  long long steps=(argc>7)?atoll(argv[7]):1000000;
  for(int i=0;i<TB;i++) et[i]=exp(-i*0.0025);
  TSTART=now(); bestE=(long long)4e18;

  skewSeq(); computeAll();
  long long iters=0; int restart=0;
  for(;;){
    if(restart>0){
      if(mode==0){ skewSeq(); }
      else {
        for(int i=1;i<=N;i++) a[i]=bestA[i];
        int fl=2+rnd(8);
        for(int q=0;q<fl;q++){ int j=1+rnd(H); a[j]=-a[j]; a[N+1-j]=-a[N+1-j]; }
      }
      computeAll();
    }
    if(mode==0){
      double T=T0, cool=pow(Tf/T0,1.0/(double)steps);
      for(long long s=0;s<steps;s++){
        int j=1+rnd(H);
        long long d=pairDelta(j);
        int acc;
        if(d<=0) acc=1;
        else { double x=(double)d/T; acc=(x<20.0)&&(ur()<et[(int)(x*400.0)]); }
        if(acc){ pairApply(j); E+=d; if(E<bestE) checkBest(); }
        iters++; T*=cool;
        if((s&8191)==0 && now()-TSTART>limit) goto done;
      }
    } else {
      /* ILS: greedy descent then perturb */
      greedy();
      if(E<bestE) checkBest();
      if(now()-TSTART>limit) goto done;
    }
    restart++;
  }
 done:
  fprintf(stderr,"done iters=%lld bestE=%lld restarts=%d\n",iters,bestE,restart);
  return 0;
}
