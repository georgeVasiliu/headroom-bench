#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
#define PAD 256
#define MAXP 128
static int bp_arr[2*PAD+N+8];
static int *bp = bp_arr+PAD;
static int a[N+2];
static int C[N];
static long long E;
static int bestA[N+2];
static long long bestE;
static unsigned long long rs;

static int pop[MAXP][N+1];
static long long popE[MAXP];
static int P;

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
  memset(bp_arr,0,sizeof bp_arr);
  for(int i=1;i<=N;i++){ a[i]=src[i]; bp[i]=src[i]; }
  E=fullE();
}
static inline int deltaOf(int i){
  int ai=bp[i]; int d=0;
  for(int k=1;k<N;k++){ int t=ai*(bp[i-k]+bp[i+k]); d += t*(t-C[k]); }
  return 4*d;
}
static inline void applyFlip(int i,int d){
  int ai=bp[i];
  for(int k=1;k<N;k++){ C[k] += -2*ai*(bp[i-k]+bp[i+k]); }
  bp[i]=-ai; a[i]=-ai; E += d;
}
static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static void tabuImprove(int maxIter,int tb,int tr){
  runBestE=E; memcpy(runBestA,a,sizeof a);
  int tabu[N+2]; memset(tabu,0,sizeof tabu);
  for(int step=1; step<=maxIter; step++){
    int bi=-1,bd=INT_MAX;
    for(int i=1;i<=N;i++){
      int d=deltaOf(i);
      if(tabu[i]>step && E+d>=runBestE) continue;
      if(d<bd){bd=d;bi=i;}
      else if(d==bd && (rnd()&1)) bi=i;
    }
    applyFlip(bi,bd);
    tabu[bi]=step+tb+rndint(tr);
    if(E<runBestE){ runBestE=E; memcpy(runBestA,a,sizeof a);
      if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof a); saveBest("/work/best.txt"); }
    }
  }
}

int main(int argc,char**argv){
  rs = 88172645463325252ull ^ (strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ull);
  if(!rs) rs=12345;
  double tlim = atof(argv[2]);
  P = atoi(argv[3]);
  int iters = atoi(argv[4]);
  int tb = atoi(argv[5]), tr = atoi(argv[6]);
  clock_t t0=clock();
  bestE=1LL<<60;
  int tmp[N+2];
  /* init population */
  for(int p=0;p<P;p++){
    for(int i=1;i<=N;i++) tmp[i]=(rnd()&1)?1:-1;
    loadA(tmp);
    tabuImprove(iters,tb,tr);
    memcpy(pop[p],runBestA,sizeof runBestA);
    popE[p]=runBestE;
  }
  long long kids=0;
  while((double)(clock()-t0) < tlim*CLOCKS_PER_SEC){
    /* pick two parents */
    int p1=rndint(P), p2=rndint(P);
    if(P>1) while(p2==p1) p2=rndint(P);
    for(int i=1;i<=N;i++) tmp[i] = (rnd()&1)? pop[p1][i] : pop[p2][i];
    loadA(tmp);
    tabuImprove(iters,tb,tr);
    kids++;
    /* replace worst if better and not duplicate */
    int worst=0; for(int p=1;p<P;p++) if(popE[p]>popE[worst]) worst=p;
    int dup=0;
    for(int p=0;p<P;p++){ if(popE[p]==runBestE && memcmp(pop[p],runBestA,sizeof runBestA)==0){dup=1;break;} }
    if(!dup && runBestE<popE[worst]){ memcpy(pop[worst],runBestA,sizeof runBestA); popE[worst]=runBestE; }
    else if(rndint(100)==0){ /* occasional random injection */
      for(int i=1;i<=N;i++) tmp[i]=(rnd()&1)?1:-1;
      loadA(tmp); tabuImprove(iters,tb,tr);
      int w=0; for(int p=1;p<P;p++) if(popE[p]>popE[w]) w=p;
      if(runBestE<popE[w]){ memcpy(pop[w],runBestA,sizeof runBestA); popE[w]=runBestE; }
    }
  }
  fprintf(stderr,"bestE=%lld kids=%lld\n",bestE,kids);
  saveBest("/work/best.txt");
  printf("%lld\n",bestE);
  return 0;
}
