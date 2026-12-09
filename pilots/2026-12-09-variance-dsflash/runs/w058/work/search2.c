#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
static int a[N], bestA[N];
static int C[N];
static long bestE;
static unsigned long long rs = 0x243F6A8885A308D3ULL;
static int tmin=8, tmax=20;
static long stag=30000;
static const char*BF="best.txt";

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double rnd01(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static long initE(void){
  long e=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;e+=(long)c*c;}
  return e;
}

static inline int deltaFlip(int j){
  const int aj=a[j];
  const int lim = j<N-1-j?j:N-1-j;
  int A=0,B=0;
  for(int k=1;k<=lim;k++){ A += C[k]*(a[j+k]+a[j-k]); B += a[j-k]*a[j+k]; }
  int res = -4*aj*A + 8*(lim+B);
  if(j<N-1-j){
    const int hi=N-1-j;
    for(int k=j+1;k<=hi;k++) res += 4 - 4*aj*C[k]*a[j+k];
  } else {
    for(int k=N-j;k<=j;k++) res += 4 - 4*aj*C[k]*a[j-k];
  }
  return res;
}

static inline void doflip(int j){
  const int aj=a[j];
  for(int k=1;k<N;k++){
    int lo = (j-k>=0)? a[j-k]:0;
    int hi = (j+k<N)? a[j+k]:0;
    C[k] -= 2*aj*(lo+hi);
  }
  a[j] = -aj;
}

static void saveBest(void){
  FILE *f=fopen(BF,"w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static int loadSeq(const char*name,int*out){
  FILE*f=fopen(name,"r"); if(!f) return 0;
  int c,i=0; while((c=fgetc(f))!=EOF && i<N){ if(c=='+') out[i++]=1; else if(c=='-') out[i++]=-1; }
  fclose(f); return i==N;
}

/* elite pool */
#define EL 10
static int elite[EL][N]; static long eliteE[EL]; static int nelite=0;

static void pushElite(long e){
  if(nelite<EL){ memcpy(elite[nelite],bestA,sizeof(bestA)); eliteE[nelite]=e; nelite++; }
  else { int w=0; for(int i=1;i<EL;i++) if(eliteE[i]>eliteE[w]) w=i; if(e<eliteE[w]){ memcpy(elite[w],bestA,sizeof(bestA)); eliteE[w]=e; } }
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  double randfrac = argc>2?atof(argv[2]):0.25;
  { const char*e=getenv("BF"); if(e) BF=e; }
  rs ^= (unsigned long long)time(NULL)*1000003ULL ^ ((unsigned long long)(now()*1e6)*2654435761ULL);
  for(int i=0;i<20;i++) xr();

  int seed[N]; int haveSeed=0;
  if(loadSeq("seed_best.txt",seed)) haveSeed=1;
  if(loadSeq(BF,seed)) haveSeed=2;
  bestE=1L<<60;
  if(haveSeed){ memcpy(a,seed,sizeof(a)); long e=initE(); bestE=e; memcpy(bestA,a,sizeof(a)); saveBest(); pushElite(e); }
  else { for(int i=0;i<N;i++) a[i]=rndn(2)?1:-1; bestE=initE(); memcpy(bestA,a,sizeof(a)); saveBest(); pushElite(bestE); }

  double t0=now();
  long runs=0, tot=0;
  while(now()-t0<tlimit){
    if(runs==0 && haveSeed) memcpy(a,seed,sizeof(a));
    else if(!haveSeed || rnd01()<randfrac){ for(int i=0;i<N;i++) a[i]=rndn(2)?1:-1; }
    else {
      int pick = nelite>1 ? rndn(nelite) : 0;
      memcpy(a,elite[pick],sizeof(a));
      int k=2+rndn(24);
      for(int t=0;t<k;t++){ int p=rndn(N); a[p]=-a[p]; }
      if(rnd01()<0.4){ int s=rndn(N-12); for(int i=s;i<s+12;i++) a[i]=rndn(2)?1:-1; }
    }
    long curE=initE();
    if(curE<bestE){ bestE=curE; memcpy(bestA,a,sizeof(a)); saveBest(); pushElite(curE); }
    int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
    long runBest=curE; int runBestA[N]; memcpy(runBestA,a,sizeof(a));
    long lastImp=0;
    long iters = 300000 + rndn(700000);
    { int c=rndn(4); tmin = (int[]){2,3,5,9}[c]; tmax = tmin + (int[]){2,3,6,10}[c]; }
    stag = 10000 + rndn(30000);
    long it;
    for(it=1; it<=iters; it++){
      int bj=-1,bd=1<<30;
      for(int j=0;j<N;j++){
        int d=deltaFlip(j);
        if(tabu[j]>it && curE+d>=bestE) continue;
        if(d<bd || (d==bd && (xr()&1))){ bd=d; bj=j; }
      }
      doflip(bj); curE+=bd;
      tabu[bj]= (int)(it + tmin + rndn(tmax-tmin+1));
      if(curE<runBest){ runBest=curE; memcpy(runBestA,a,sizeof(a)); lastImp=it;
        if(curE<bestE){ bestE=curE; memcpy(bestA,a,sizeof(a)); saveBest(); pushElite(curE);
          if(getenv("VERB")) fprintf(stderr,"  t=%.1f E=%ld\n",now()-t0,bestE); } }
      if(it-lastImp>stag){
        memcpy(a,runBestA,sizeof(a)); curE=initE();
        int k=3+rndn(14);
        for(int t=0;t<k;t++){ int p=rndn(N); a[p]=-a[p]; }
        curE=initE();
        for(int i=0;i<N;i++) tabu[i]=0;
        lastImp=it;
      }
      if((it&255)==0 && now()-t0>tlimit){ iters=it; break; }
    }
    tot+=it;
    runs++;
  }
  printf("runs=%ld flips=%ld bestE=%ld F=%.4f rate=%.0f/s\n",runs,tot,bestE,(double)N*N/(2.0*bestE),tot/(now()-t0));
  saveBest();
  return 0;
}
