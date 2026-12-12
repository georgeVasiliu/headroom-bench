#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
#define PAD 320
#define MAXE 32

static int apad[2*PAD+N+8];
static int *ap = apad+PAD;      /* padded +-1, zero outside 1..N */
static int a[N+2];
static int C[N];
static int d[N+2];
static long long E;
static int bestA[N+2];
static long long bestE;
static unsigned long long rs;

static int elA[MAXE][N+2];
static long long elE[MAXE];
static int elN;

static int runBestA[N+2];
static long long runBestE;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)((rnd()>>11)%(unsigned)m); }

static long long fullE(void){
  long long e=0;
  for(int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k]; C[k]=s; e+=(long long)s*s; }
  return e;
}
static void loadA(const int *src){
  memset(apad,0,sizeof apad);
  for(int i=1;i<=N;i++){ a[i]=src[i]; ap[i]=src[i]; }
  E=fullE();
}
static inline void scanDeltas(void){
  for(int i=1;i<=N;i++) d[i]=0;
  for(int k=1;k<N;k++){
    const int ck=C[k];
    const int *m = ap-k, *p = ap+k, *q = ap;
    for(int i=1;i<=N;i++){
      int t = q[i]*(m[i]+p[i]);
      d[i] += t*(t-ck);
    }
  }
  for(int i=1;i<=N;i++) d[i]*=4;
}
static inline void rawFlip(int i){
  int ai=ap[i];
  for(int k=1;k<N;k++){ C[k] += -2*ai*(ap[i-k]+ap[i+k]); }
  ap[i]=-ai; a[i]=-ai;
}
static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void tryAddElite(const int *s,long long e){
  if(elN<MAXE){ memcpy(elA[elN],s,sizeof(int)*(N+2)); elE[elN]=e; elN++; return; }
  int w=0; for(int i=1;i<MAXE;i++) if(elE[i]>elE[w]) w=i;
  if(e<elE[w]){ memcpy(elA[w],s,sizeof(int)*(N+2)); elE[w]=e; }
}

static void tabuRun(int maxIter,int tb,int tr,int stall){
  runBestE=E; memcpy(runBestA,a,sizeof a);
  int tabu[N+2]; memset(tabu,0,sizeof tabu);
  int noimp=0;
  for(int step=1; step<=maxIter; step++){
    scanDeltas();
    int bi=-1,bd=INT_MAX;
    for(int i=1;i<=N;i++){
      int di=d[i];
      if(tabu[i]>step && E+di>=runBestE) continue;
      if(di<bd){bd=di;bi=i;}
      else if(di==bd && (rnd()&1)) bi=i;
    }
    if(bi<0) break;
    rawFlip(bi); E+=bd;
    tabu[bi]=step+tb+rndint(tr);
    if(E<runBestE){
      runBestE=E; memcpy(runBestA,a,sizeof a); noimp=0;
      if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof a); saveBest("/work/best.txt"); }
    } else if(++noimp>stall) break;
  }
  tryAddElite(runBestA,runBestE);
}

int main(int argc,char**argv){
  rs = 88172645463325252ull ^ (strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ull);
  if(!rs) rs=12345;
  double tlim=atof(argv[2]);
  int iters=atoi(argv[3]);
  int tb=atoi(argv[4]), tr=atoi(argv[5]);
  int stall=atoi(argv[6]);
  clock_t t0=clock();
  bestE=1LL<<60; elN=0;
  int tmp[N+2];
  /* seed elites with random starts */
  for(int i=1;i<=N;i++) tmp[i]=(rnd()&1)?1:-1;
  loadA(tmp); tabuRun(iters,tb,tr,stall);
  long long runs=0;
  while((double)(clock()-t0) < tlim*CLOCKS_PER_SEC){
    runs++;
    int mode=rndint(100);
    if(elN>0 && mode<40){
      int p=rndint(elN);
      memcpy(tmp,elA[p],sizeof(int)*(N+2));
      int k=6+rndint(20);
      for(int j=0;j<k;j++){ int i=1+rndint(N); tmp[i]=-tmp[i]; }
    } else if(elN>1 && mode<70){
      int p1=rndint(elN),p2=rndint(elN);
      while(p2==p1) p2=rndint(elN);
      for(int i=1;i<=N;i++) tmp[i]=(rnd()&1)?elA[p1][i]:elA[p2][i];
    } else {
      for(int i=1;i<=N;i++) tmp[i]=(rnd()&1)?1:-1;
    }
    loadA(tmp);
    tabuRun(iters,tb,tr,stall);
  }
  fprintf(stderr,"bestE=%lld runs=%lld elN=%d\n",bestE,runs,elN);
  saveBest("/work/best.txt");
  printf("%lld\n",bestE);
  return 0;
}
