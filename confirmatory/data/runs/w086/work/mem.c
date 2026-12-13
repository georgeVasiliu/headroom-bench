#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define MAXN 200
#define SZ (3*MAXN+8)
#define MAXP 64

static int N=178;
static int A[SZ];
static int C[MAXN];
static int sv[MAXN], qv[MAXN];
static int tabu[MAXN];
static long long E;
static double TL;
static struct timespec ts0;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned)n); }
#define GB(i) (A[N+(i)])

static int pop[MAXP][MAXN];
static long long popE[MAXP];
static int P, LS, DMIN, STAG;
static int bestSeq[MAXN];
static long long bestE;
static int tmpSeq[MAXN];

static double now(void){
  struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-ts0.tv_sec)+(t.tv_nsec-ts0.tv_nsec)*1e-9;
}
static void recompute(void){
  int k,i;
  for(k=1;k<N;k++){ int c=0; for(i=1;i+k<=N;i++) c+=GB(i)*GB(i+k); C[k]=c; }
  E=0; for(k=1;k<N;k++) E+=(long long)C[k]*C[k];
}
static void fullscan(void){
  int j,k;
  for(j=1;j<=N;j++){ sv[j]=0; qv[j]=0; }
  for(k=1;k<N;k++){
    int c=C[k];
    const int* up=A+N+k; const int* dn=A+N-k;
    for(j=1;j<=N;j++){ sv[j]+=c*(up[j]+dn[j]); qv[j]+=up[j]*dn[j]; }
  }
}
static inline void flip(int i){
  int ai=GB(i); int k; long long dE=0;
  const int* p=A+N+i;
  for(k=1;k<N;k++){ int d=-2*ai*(p[k]+p[-k]); dE+=2LL*C[k]*d+(long long)d*d; C[k]+=d; }
  A[N+i]=-ai; E+=dE;
}
static void saveBest(const char*path){
  FILE*f=fopen(path,"w"); int i;
  for(i=1;i<=N;i++) fputc(bestSeq[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

/* tabu search from current A, up to LS iterations (or until stagnation), leaves best found in A */
static long long ts(const char*out){
  int j,k;
  recompute(); fullscan();
  long long rb=E; for(j=1;j<=N;j++) tmpSeq[j]=GB(j);
  for(j=1;j<=N;j++) tabu[j]=0;
  long long lastImp=0;
  int stag = STAG;
  for(long long it=1; it<=LS; it++){
    long long thr = bestE - E;
    long long bd=LLONG_MAX; int bj=-1;
    for(j=1;j<=N;j++){
      long long d = -4LL*GB(j)*sv[j] + 4LL*(N-1) + 8LL*qv[j];
      if(tabu[j]>it && d>=thr) continue;
      if(d<bd || (d==bd && (rnd()&1))){ bd=d; bj=j; }
    }
    if(bj<0) bj=1+rndn(N);
    int ai=GB(bj);
    flip(bj);
    tabu[bj]=it+4+rndn(11);
    { int jlo=(bj+1)>>1, jhi=(N+bj)>>1;
      for(j=jlo;j<=jhi;j++){ if(j==bj) continue; qv[j]-=2*ai*GB(2*j-bj); } }
    { for(j=1;j<=N;j++) sv[j]=0;
      for(k=1;k<N;k++){ int c=C[k]; const int* up=A+N+k; const int* dn=A+N-k;
        for(j=1;j<=N;j++) sv[j]+=c*(up[j]+dn[j]); } }
    if(E<rb){ rb=E; lastImp=it; for(j=1;j<=N;j++) tmpSeq[j]=GB(j); }
    if(it-lastImp>stag) break;
  }
  for(j=1;j<=N;j++) A[N+j]=tmpSeq[j];
  recompute();
  if(rb<bestE){ bestE=rb; for(j=1;j<=N;j++) bestSeq[j]=tmpSeq[j]; saveBest(out); }
  return rb;
}

int main(int argc,char**argv){
  unsigned long long seed = argc>1? strtoull(argv[1],0,10):1;
  TL = argc>2? atof(argv[2]) : 10.0;
  const char*out = argc>3? argv[3] : "/tmp/mem.txt";
  P = argc>4? atoi(argv[4]) : 20;
  LS = argc>5? atoi(argv[5]) : 20000;
  DMIN = argc>6? atoi(argv[6]) : 10;
  if(argc>7) N=atoi(argv[7]);
  if(P>MAXP) P=MAXP;
  STAG = argc>8? atoi(argv[8])*N : 8*N;
  clock_gettime(CLOCK_MONOTONIC,&ts0);
  rs = seed*2862933555777941757ULL + 3037000493ULL; if(!rs) rs=1;
  bestE=LLONG_MAX;
  int i,j,p;
  for(p=0;p<P;p++){
    for(i=1;i<=N;i++) A[N+i]=(rnd()&1)?1:-1;
    popE[p]=ts(out);
    for(i=1;i<=N;i++) pop[p][i]=GB(i);
    if(now()>TL) break;
  }
  long long kids=0;
  while(now()<TL){
    int p1=rndn(P), p2=rndn(P);
    if(P>1) while(p2==p1) p2=rndn(P);
    for(i=1;i<=N;i++) A[N+i]= (rnd()&1)? pop[p1][i] : pop[p2][i];
    long long e=ts(out);
    kids++;
    int w=0; for(p=1;p<P;p++) if(popE[p]>popE[w]) w=p;
    if(e<popE[w]){
      int ok=1;
      for(p=0;p<P;p++){ if(popE[p]==e){ int d=0; for(i=1;i<=N;i++) d+=(pop[p][i]!=GB(i)); if(d<DMIN) {ok=0;break;} } }
      if(ok){ popE[w]=e; for(i=1;i<=N;i++) pop[w][i]=GB(i); }
    }
    if(getenv("V")&&(kids%100==0)) fprintf(stderr,"kids=%lld best=%lld t=%.1f\n",kids,bestE,now());
  }
  fprintf(stderr,"N=%d kids=%lld best=%lld t=%.1f\n",N,kids,bestE,now());
  return 0;
}
