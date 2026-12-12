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
static inline int rnd(int m){ return (int)(xr()%(uint64_t)m); }

static long long bestE;
static int bestA[N+1];
static const char *outpath;
static double TSTART;

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void computeAll(void){
  E=0;
  for(int k=1;k<N;k++){ long long c=0; for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k]; C[k]=c; E+=c*c; }
}
static inline long long deltaFlip(int j){
  long long d=0; int aj=a[j]; const int *p=a+j;
  for(int k=1;k<N;k++){ int s=p[k]+p[-k]; d+=(long long)s*(s-aj*C[k]); }
  return 4*d;
}
static inline void applyFlip(int j){
  int aj=a[j]; const int *p=a+j;
  for(int k=1;k<N;k++) C[k]-=2*aj*(p[k]+p[-k]);
  a[j]=-aj;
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

int main(int argc,char**argv){
  /* args: seed seconds outpath [seedfile] [tenure_lo tenure_hi] [stagn] */
  rs = 0x243F6A8885A308D3ULL*(uint64_t)(atoi(argv[1])+1)+7;
  for(int i=0;i<20;i++) xr();
  double limit=atof(argv[2]);
  outpath=argv[3];
  int tlo = (argc>5)? atoi(argv[5]) : 8;
  int thi = (argc>6)? atoi(argv[6]) : 18;
  long long stagn = (argc>7)? atoll(argv[7]) : 30000;
  TSTART=now();
  bestE=(long long)4e18;

  int *tabu = calloc(N+2,sizeof(int));
  long long *d = malloc((N+2)*sizeof(long long));
  long long iters=0, lastImp=0;
  int restart=0;
  for(;;){
    if(argc>4 && restart==0){
      FILE *f=fopen(argv[4],"r"); int c,i=1; memset(Abuf,0,sizeof Abuf);
      if(f){ while((c=fgetc(f))!=EOF){ if(c=='+')a[i++]=1; else if(c=='-')a[i++]=-1; if(i>N)break; } fclose(f);} 
      else { for(int q=1;q<=N;q++) a[q]=(xr()&1)?1:-1; }
    } else {
      memset(Abuf,0,sizeof Abuf);
      if(restart>0 && bestE<(long long)4e18 && rnd(3)!=0){
        for(int i=1;i<=N;i++) a[i]=bestA[i];
        int fl=3+rnd(12);
        for(int q=0;q<fl;q++){ int j=1+rnd(N); a[j]=-a[j]; }
      } else {
        for(int i=1;i<=N;i++) a[i]=(xr()&1)?1:-1;
      }
    }
    computeAll();
    memset(tabu,0,sizeof(int)*(N+2));
    long long it=0;
    if(E<bestE) checkBest();
    for(;;){
      it++; iters++;
      long long mn=1LL<<62; int mj=0;
      for(int j=1;j<=N;j++){
        long long dj=deltaFlip(j);
        d[j]=dj;
        if(tabu[j] && !(E+dj<bestE)) continue;
        if(dj<mn){ mn=dj; mj=j; }
      }
      if(mj==0){ /* all tabu: pick random */ mj=1+rnd(N); mn=d[mj]; }
      applyFlip(mj); E+=mn;
      tabu[mj]=1; /* placeholder set below */
      tabu[mj] = (int)(it + tlo + rnd(thi-tlo+1));
      if(E<bestE){ checkBest(); lastImp=iters; }
      if(it - 0 > 0 && (it%64)==0 && now()-TSTART>limit) goto done;
      if(it>stagn && iters-lastImp>stagn){ break; }
    }
    restart++;
    if(now()-TSTART>limit) break;
  }
 done:
  fprintf(stderr,"done iters=%lld bestE=%lld restarts=%d\n",iters,bestE,restart);
  return 0;
}
