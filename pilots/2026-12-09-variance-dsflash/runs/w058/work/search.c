#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
static int a[N], bestA[N];
static int C[N];
static long E, bestE;
static unsigned long long rs = 0x243F6A8885A308D3ULL;
static int tmin=6, tmax=14;
static long stag=20000;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(xr()%(unsigned long long)n); }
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

static const char*BF="best.txt";
static void saveBest(void){
  FILE *f=fopen(BF,"w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static long bruteE(int *s){
  long e=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=s[i]*s[i+k];e+=(long)c*c;}
  return e;
}

static int loadSeq(const char*name,int*out){
  FILE*f=fopen(name,"r"); if(!f) return 0;
  int c,i=0; while((c=fgetc(f))!=EOF && i<N){ if(c=='+') out[i++]=1; else if(c=='-') out[i++]=-1; }
  fclose(f); return i==N;
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  if(argc>2) tmin=atoi(argv[2]);
  if(argc>3) tmax=atoi(argv[3]);
  long iters = argc>4?atol(argv[4]):30000;
  double randfrac = argc>5?atof(argv[5]):0.25;
  if(argc>6) stag=atol(argv[6]);
  rs ^= (unsigned long long)time(NULL)*1000003ULL + (unsigned long long)(now()*1e6);
  for(int i=0;i<10;i++) xr();

  int seed[N]; int haveSeed=0;
  { const char*e=getenv("BF"); if(e) BF=e; }
  if(loadSeq("seed_best.txt",seed)) haveSeed=1;
  if(loadSeq(BF,seed)) haveSeed=2;

  bestE = 1L<<60;
  if(haveSeed){ memcpy(a,seed,sizeof(a)); long e=initE(); bestE=e; memcpy(bestA,a,sizeof(a)); saveBest(); }
  else { for(int i=0;i<N;i++) a[i]= rndn(2)?1:-1; bestE=initE(); memcpy(bestA,a,sizeof(a)); saveBest(); }

  double t0=now();
  long restarts=0, totalflips=0;
  while(now()-t0 < tlimit){
    if(restarts==0 && haveSeed){ memcpy(a,seed,sizeof(a)); }
    else if(!haveSeed || (double)rndn(1000)/1000.0 < randfrac){ for(int i=0;i<N;i++) a[i]= rndn(2)?1:-1; }
    else {
      memcpy(a,bestA,sizeof(a));
      int k = 1 + rndn(8);
      for(int t=0;t<k;t++){ int p=rndn(N); a[p]= -a[p]; }
      if(rndn(3)==0){ int s=rndn(N-15); for(int i=s;i<s+15;i++) a[i]= rndn(2)?1:-1; }
    }
    long curE=initE();
    if(curE<bestE){ bestE=curE; memcpy(bestA,a,sizeof(a)); saveBest(); }
    int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
    long runBest=curE; int runBestA[N]; memcpy(runBestA,a,sizeof(a));
    long lastImp=0;
    for(long it=1; it<=iters; it++){
      int bj=-1,bd=1<<30;
      for(int j=0;j<N;j++){
        int d=deltaFlip(j);
        if(tabu[j]>it && curE+d>=bestE) continue;
        if(d<bd || (d==bd && (xr()&1))){ bd=d; bj=j; }
      }
      doflip(bj); curE+=bd;
      tabu[bj]= (int)(it + tmin + rndn(tmax-tmin+1));
      if(curE<runBest){ runBest=curE; memcpy(runBestA,a,sizeof(a)); lastImp=it;
        if(curE<bestE){ bestE=curE; memcpy(bestA,a,sizeof(a)); saveBest(); } }
      if(stag>0 && it-lastImp>stag){
        memcpy(a,runBestA,sizeof(a)); curE=initE();
        int k=3+rndn(12);
        for(int t=0;t<k;t++){ int p=rndn(N); a[p]=-a[p]; }
        curE=initE();
        for(int i=0;i<N;i++) tabu[i]=0;
        lastImp=it;
        if(curE<runBest){ runBest=curE; memcpy(runBestA,a,sizeof(a)); if(curE<bestE){ bestE=curE; memcpy(bestA,a,sizeof(a)); saveBest(); } }
      }
      if((it&255)==0 && now()-t0>tlimit) { iters=it; break; }
    }
    totalflips+=iters;
    if(getenv("VERB")) fprintf(stderr,"restart %ld: start=%ld runBest=%ld global=%ld\n",restarts,curE,runBest,bestE);
    restarts++;
  }
  printf("restarts=%ld flips=%ld bestE=%ld F=%.4f time=%.1f rate=%.0f/s\n",restarts,totalflips,bestE,(double)N*N/(2.0*bestE),now()-t0,totalflips/(now()-t0));
  saveBest();
  return 0;
}
