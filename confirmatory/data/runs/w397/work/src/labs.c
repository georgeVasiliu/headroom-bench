#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178

static int a[N], C[N];
static long long Ecur, bestE;
static int bestSeq[N];
static int tabuUntil[N];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rndi(int m){return (int)(rnd()%(unsigned)m);}

static long long calcE(int *s,int *c){
  long long e=0;
  for(int k=1;k<N;k++){
    int x=0;
    for(int i=0;i<N-k;i++) x+=s[i]*s[i+k];
    c[k]=x; e+=(long long)x*x;
  }
  return e;
}

static double tstart;
static inline double elapsed(void){return (double)clock()/CLOCKS_PER_SEC;}

static void savebest(const char *path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(bestSeq[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

/* returns energy at end of the run */
static void tabu_run(int maxIter, int tenLo, int tenHi, int stag, const char *path, double tlim){
  long long e = calcE(a,C);
  memcpy(bestSeq,a,sizeof(a));
  bestE = e;
  int bl_seq[N]; memcpy(bl_seq,a,sizeof(a)); long long bl=e;
  for(int i=0;i<N;i++) tabuUntil[i]=0;
  int lastImp=0;
  for(int iter=0; iter<maxIter; iter++){
    if((iter&1023)==0 && elapsed()>tlim) break;
    int bestI=-1; long long bestDelta=0;
    int anyAllowed=0;
    long long bestDeltaAny=0; int bestIAny=-1;
    for(int i=0;i<N;i++){
      int ai=a[i];
      long long delta=0;
      int kmax = (i < N-1-i)? i : N-1-i;
      for(int k=1;k<=kmax;k++){
        int s=a[i-k]+a[i+k];
        delta += -4LL*ai*C[k]*s + 4LL*s*s;
      }
      for(int k=kmax+1;k<N;k++){
        int s=0;
        if(i-k>=0) s+=a[i-k];
        if(i+k<N) s+=a[i+k];
        if(s) delta += -4LL*ai*C[k]*s + 4LL*s*s;
      }
      if(bestIAny<0 || delta<bestDeltaAny){bestDeltaAny=delta;bestIAny=i;}
      int isTabu = (tabuUntil[i] > iter);
      if(!isTabu || e+delta < bl){
        if(!anyAllowed || delta<bestDelta){bestDelta=delta;bestI=i;anyAllowed=1;}
      }
    }
    int j = anyAllowed? bestI : bestIAny;
    long long d = anyAllowed? bestDelta : bestDeltaAny;
    int aj=a[j];
    for(int k=1;k<N;k++){
      int s=0; if(j-k>=0)s+=a[j-k]; if(j+k<N)s+=a[j+k];
      C[k] += -2*aj*s;
    }
    a[j]=-aj; e+=d;
    tabuUntil[j]=iter+tenLo+rndi(tenHi-tenLo+1);
    if(e<bl){bl=e; memcpy(bl_seq,a,sizeof(a)); lastImp=iter;}
    if(e<bestE){bestE=e; memcpy(bestSeq,a,sizeof(a)); savebest(path);}
    if(iter-lastImp>stag){
      /* restart */
      if((rnd()&3)==0){
        for(int i=0;i<N;i++) a[i] = (rnd()&1)?1:-1;
      } else {
        memcpy(a,bl_seq,sizeof(a));
        int p = 4+rndi(N/8);
        for(int t=0;t<p;t++){int q=rndi(N); a[q]=-a[q];}
      }
      e=calcE(a,C);
      memcpy(bl_seq,a,sizeof(a)); bl=e;
      for(int i=0;i<N;i++) tabuUntil[i]=0;
      lastImp=iter;
    }
  }
}

int main(int argc,char**argv){
  double tlim = (argc>1)? atof(argv[1]) : 10.0;
  int seed = (argc>2)? atoi(argv[2]) : 12345;
  int tenLo = (argc>3)? atoi(argv[3]) : 5;
  int tenHi = (argc>4)? atoi(argv[4]) : 15;
  int stag = (argc>5)? atoi(argv[5]) : 20000;
  const char*path = (argc>6)? argv[6] : "/work/best.txt";
  rs ^= (unsigned long long)seed*0x9E3779B97F4A7C15ULL + 12345;
  for(int i=0;i<10;i++) rnd();
  tstart = elapsed();
  for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
  tabu_run(1<<30, tenLo, tenHi, stag, path, tlim);
  printf("best E=%lld score=%lld\n", bestE, 15842000000LL/bestE);
  return 0;
}
