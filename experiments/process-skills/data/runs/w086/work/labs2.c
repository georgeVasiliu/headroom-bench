#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

static int N=178;
static int a[300];      /* 1..N, values +-1 ; index 0 and N+1 unused (kept 0-safe) */
static int C[300];      /* correlations k=1..N-1 */
static long long E;
static int sv[300], qv[300];
static int tabu[300];
static int curSeq[300];
static long long bestE;
static double TL;
static struct timespec ts0;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static double now(void){
  struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-ts0.tv_sec)+(t.tv_nsec-ts0.tv_nsec)*1e-9;
}

static void recompute(void){
  int k,i;
  for(k=1;k<N;k++){ int c=0; for(i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(k=1;k<N;k++) E+=(long long)C[k]*C[k];
}

/* recompute sv[j] = sum_k C[k]*(a[j+k]+a[j-k]) and qv[j]=sum_{both in range} a[j+k]*a[j-k] */
static void scan(void){
  int j,k;
  for(j=1;j<=N;j++){ sv[j]=0; qv[j]=0; }
  for(k=1;k<N;k++){
    int c=C[k];
    const int* ak=a+k;
    int lim=N-k;
    for(j=1;j<=lim;j++) sv[j]+=c*ak[j];
    const int* am=a-k;
    for(j=k+1;j<=N;j++) sv[j]+=c*am[j];
    for(j=k+1;j<=lim;j++) qv[j]+=a[j+k]*a[j-k];
  }
}

static inline long long dEof(int j){
  return -4LL*a[j]*sv[j] + 4LL*(N-1) + 8LL*qv[j];
}

static inline void flip(int i){
  int ai=a[i]; int k;
  for(k=1;k<N;k++){
    int hi = (i+k<=N)? a[i+k]:0;
    int lo = (i-k>=1)? a[i-k]:0;
    int d = -2*ai*(hi+lo);
    E += 2LL*C[k]*d + (long long)d*d;
    C[k]+=d;
  }
  a[i]=-ai;
}

static void saveBest(const char*path){
  FILE*f=fopen(path,"w"); int i;
  for(i=1;i<=N;i++) fputc(curSeq[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static int loadSeq(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  int c,i=0;
  while((c=fgetc(f))!=EOF){ if(c=='+'){ if(++i<=N) a[i]=1; } else if(c=='-'){ if(++i<=N) a[i]=-1; } }
  fclose(f);
  if(i!=N) return 0;
  recompute(); return 1;
}

int main(int argc,char**argv){
  /* args: seed TL outfile tlo thi stag mode initfile */
  unsigned long long seed = argc>1? strtoull(argv[1],0,10):12345;
  TL = argc>2? atof(argv[2]) : 10.0;
  const char*out = argc>3? argv[3] : "/tmp/best.txt";
  int tlo = argc>4? atoi(argv[4]) : 6;
  int thi = argc>5? atoi(argv[5]) : 14;
  int stag = argc>6? atoi(argv[6]) : 2000;
  int mode = argc>7? atoi(argv[7]) : 0;  /* 0 = restart random, 1 = perturb best, 2 = single long run */
  const char*initf = argc>8? argv[8] : 0;
  clock_gettime(CLOCK_MONOTONIC,&ts0);
  rs = seed*2862933555777941757ULL + 3037000493ULL; if(!rs) rs=1;

  bestE = LLONG_MAX;
  int haveInit=0;
  if(initf && loadSeq(initf)){ haveInit=1; for(int i=1;i<=N;i++) curSeq[i]=a[i]; bestE=E; saveBest(out); }

  long long runs=0, totit=0;
  int t;
  while(now()<TL){
    if(mode==0 || (mode==1 && !haveInit) || !haveInit){
      for(int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
      recompute();
    } else if(mode==1){
      /* perturb current best */
      for(int i=1;i<=N;i++) a[i]=curSeq[i];
      int q=2+(int)(rnd()%6);
      for(int t2=0;t2<q;t2++) a[1+(rnd()%N)] *= -1;
      recompute();
    } else {
      if(runs>0) break;
      for(int i=1;i<=N;i++) a[i]=curSeq[i];
      recompute();
    }
    haveInit=1;
    if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) curSeq[i]=a[i]; saveBest(out); }
    for(t=1;t<=N;t++) tabu[t]=0;
    long long it=0, lastImp=0;
    long long runBest=E;
    for(;;){
      it++;
      if((it&1023)==0 && now()>TL) break;
      /* scan */
      int j,k;
      for(j=1;j<=N;j++){ sv[j]=0; qv[j]=0; }
      for(k=1;k<N;k++){
        int c=C[k]; const int* ak=a+k; int lim=N-k; const int* am=a-k;
        for(j=1;j<=lim;j++) sv[j]+=c*ak[j];
        for(j=k+1;j<=N;j++) sv[j]+=c*am[j];
        for(j=k+1;j<=lim;j++) qv[j]+=a[j+k]*a[j-k];
      }
      long long bd=LLONG_MAX; int bj=-1;
      for(j=1;j<=N;j++){
        long long d = -4LL*a[j]*sv[j] + 4LL*(N-1) + 8LL*qv[j];
        if(tabu[j]>it && !(E+d<bestE)) continue;
        if(d<bd){ bd=d; bj=j; }
      }
      if(bj<0){ bj=1+(int)(rnd()%N); }
      flip(bj);
      tabu[bj]=it + tlo + (int)(rnd()%(unsigned)(thi-tlo+1));
      if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) curSeq[i]=a[i]; saveBest(out); }
      if(E<runBest){ runBest=E; lastImp=it; }
      else if(it-lastImp>stag && mode!=2) break;
      if(mode==2 && it>4000000000LL) break;
    }
    totit+=it; runs++;
    if(getenv("V")) fprintf(stderr,"run %lld iters %lld runBest %lld best %lld t=%.1f\n",runs,it,runBest,bestE,now());
  }
  fprintf(stderr,"runs=%lld totit=%lld best=%lld t=%.2f\n",runs,totit,bestE,now());
  return 0;
}
