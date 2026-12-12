#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define MAXN 200
#define SZ (3*MAXN+8)

static int N=178;
static int A[SZ];       /* A[N+i]=a_i, zero elsewhere */
static int C[MAXN];     /* C[k], k=1..N-1 */
static int sv[MAXN], qv[MAXN];
static int tabu[MAXN];
static long long E;
static int curSeq[MAXN];
static long long bestE;
static double TL;
static struct timespec ts0;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned)n); }

static double now(void){
  struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-ts0.tv_sec)+(t.tv_nsec-ts0.tv_nsec)*1e-9;
}

static void setbit(int i,int v){ A[N+i]=v; }
static int getbit(int i){ return A[N+i]; }

static void recompute(void){
  int k,i;
  for(k=1;k<N;k++){ int c=0; for(i=1;i+k<=N;i++) c+=getbit(i)*getbit(i+k); C[k]=c; }
  E=0; for(k=1;k<N;k++) E+=(long long)C[k]*C[k];
}

static inline void flip(int i){
  int ai=getbit(i); int k; long long dE=0;
  const int* p=A+N+i;
  for(k=1;k<N;k++){
    int d = -2*ai*(p[k]+p[-k]);
    dE += 2*(long long)C[k]*d + (long long)d*d;
    C[k]+=d;
  }
  setbit(i,-ai); E+=dE;
}

static void saveBest(const char*path){
  FILE*f=fopen(path,"w"); int i;
  for(i=1;i<=N;i++) fputc(curSeq[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static int loadSeq(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  int c,i=0;
  while((c=fgetc(f))!=EOF){ if(c=='+'){ if(++i<=N) setbit(i,1); } else if(c=='-'){ if(++i<=N) setbit(i,-1); } }
  fclose(f);
  if(i!=N) return 0;
  recompute(); return 1;
}

int main(int argc,char**argv){
  /* args: seed TL outfile tlo thi stag mode [initfile] */
  unsigned long long seed = argc>1? strtoull(argv[1],0,10):12345;
  TL = argc>2? atof(argv[2]) : 10.0;
  const char*out = argc>3? argv[3] : "/tmp/best.txt";
  int tlo = argc>4? atoi(argv[4]) : 6;
  int thi = argc>5? atoi(argv[5]) : 14;
  int stag = argc>6? atoi(argv[6]) : 20000;
  int mode = argc>7? atoi(argv[7]) : 0;  /* 0=random restart, 1=perturb best, 2=one long run */
  const char*initf = argc>8? argv[8] : 0;
  clock_gettime(CLOCK_MONOTONIC,&ts0);
  rs = seed*2862933555777941757ULL + 3037000493ULL; if(!rs) rs=1;

  bestE = LLONG_MAX;
  int haveBest=0;
  if(initf && loadSeq(initf)){
    haveBest=1; for(int i=1;i<=N;i++) curSeq[i]=getbit(i); bestE=E; saveBest(out);
  }
  long long runs=0, totit=0;
  int j,k,t;
  while(now()<TL){
    if(mode==2 && runs>0) break;
    if(mode==1 && haveBest){
      for(int i=1;i<=N;i++) setbit(i,curSeq[i]);
      int q=2+rndn(6);
      for(int t2=0;t2<q;t2++){ int i=1+rndn(N); setbit(i,-getbit(i)); }
      recompute();
    } else {
      for(int i=1;i<=N;i++) setbit(i,(rnd()&1)?1:-1);
      recompute();
    }
    haveBest=1;
    if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) curSeq[i]=getbit(i); saveBest(out); }
    for(t=1;t<=N;t++) tabu[t]=0;
    long long it=0, lastImp=0, runBest=E;
    for(;;){
      it++;
      if((it&511)==0 && now()>TL) break;
      for(j=1;j<=N;j++){ sv[j]=0; qv[j]=0; }
      for(k=1;k<N;k++){
        int c=C[k];
        const int* up=A+N+k; const int* dn=A+N-k;
        for(j=1;j<=N;j++) sv[j]+=c*(up[j]+dn[j]);
        for(j=1;j<=N;j++) qv[j]+=up[j]*dn[j];
      }
      long long thr = bestE - E;
      long long bd=LLONG_MAX; int bj=-1;
      const long long BIG=1LL<<50;
      for(j=1;j<=N;j++){
        long long d = -4LL*getbit(j)*sv[j] + 4LL*(N-1) + 8LL*qv[j];
        long long dd = (tabu[j]>it && d>=thr) ? (BIG + d) : d;
        if(dd<bd){ bd=dd; bj=j; }
      }
      if(bj<0) bj=1+rndn(N);
      flip(bj);
      tabu[bj]=it + tlo + rndn(thi-tlo+1);
      if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) curSeq[i]=getbit(i); saveBest(out); }
      if(E<runBest){ runBest=E; lastImp=it; }
      else if(mode!=2 && it-lastImp>stag) break;
    }
    totit+=it; runs++;
    if(getenv("V")) fprintf(stderr,"run %lld it %lld runBest %lld best %lld t=%.1f\n",runs,it,runBest,bestE,now());
  }
  fprintf(stderr,"runs=%lld totit=%lld best=%lld t=%.2f\n",runs,totit,bestE,now());
  return 0;
}
