#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 178
#define MAXP 64
static int Abuf[4*N+64];
static int *a = Abuf + N + 16;
static long long C[N];
static long long E;

static uint64_t rs;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(uint64_t)m); }

static long long bestE; static int bestA[N+1];
static const char *outpath; static double TSTART;
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void computeAll(void){
  E=0;
  for(int k=1;k<N;k++){ long long c=0; for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k]; C[k]=c; E+=c*c; }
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
static void descend(void){
  for(;;){
    long long mn=1LL<<62; int mj=0;
    for(int j=1;j<=N;j++){
      long long d=0; int aj=a[j]; const int *p=a+j;
      for(int k=1;k<N;k++){ int s=p[k]+p[-k]; d+=(long long)s*(s-aj*C[k]); }
      if(d<mn){ mn=d; mj=j; }
    }
    if(mn>=0) return;
    applyFlip(mj); E+=mn;
  }
}
int main(int argc,char**argv){
  /* args: seed seconds out P */
  rs=0x13198A2E03707344ULL*(uint64_t)(atoi(argv[1])+1)+13;
  for(int i=0;i<20;i++) xr();
  double limit=atof(argv[2]); outpath=argv[3];
  int P=atoi(argv[4]); if(P>MAXP) P=MAXP;
  TSTART=now(); bestE=(long long)4e18;
  static int pop[MAXP][N+1]; static long long popE[MAXP];
  long long descents=0;
  /* init population */
  for(int i=0;i<P;i++){
    memset(Abuf,0,sizeof Abuf);
    for(int q=1;q<=N;q++) a[q]=(xr()&1)?1:-1;
    computeAll(); descend(); descents++;
    for(int q=1;q<=N;q++) pop[i][q]=a[q];
    popE[i]=E;
    if(E<bestE) checkBest();
    if(now()-TSTART>limit) break;
  }
  /* main loop */
  long long iter=0;
  while(now()-TSTART<limit){
    iter++;
    int p1=rnd(P),p2=rnd(P),p3=rnd(P);
    int b1 = (popE[p1]<popE[p2])?p1:p2;
    int b2 = (popE[p3]<popE[p2])?p3:p2;
    if(b1==b2) b2 = rnd(P);
    memset(Abuf,0,sizeof Abuf);
    int mask=rnd(1<<16);
    for(int q=1;q<=N;q++){ a[q] = ((mask>>(q&15))&1)? pop[b1][q] : pop[b2][q]; }
    int nm = (xr()&1)? 1+rnd(3) : 0;
    for(int t=0;t<nm;t++) a[1+rnd(N)] = -a[1+rnd(N)];  /* note: possible double flip, harmless */
    computeAll(); descend(); descents++;
    if(E<bestE) checkBest();
    /* replace worst if better */
    int w=0; for(int i=1;i<P;i++) if(popE[i]>popE[w]) w=i;
    if(E<popE[w]){
      for(int q=1;q<=N;q++) pop[w][q]=a[q];
      popE[w]=E;
    } else if((iter%2000)==0){
      /* random immigrant */
      memset(Abuf,0,sizeof Abuf);
      for(int q=1;q<=N;q++) a[q]=(xr()&1)?1:-1;
      computeAll(); descend(); descents++;
      if(E<bestE) checkBest();
      for(int q=1;q<=N;q++) pop[w][q]=a[q]; popE[w]=E;
    }
  }
  fprintf(stderr,"done iters=%lld descents=%lld bestE=%lld\n",iter,descents,bestE);
  return 0;
}
