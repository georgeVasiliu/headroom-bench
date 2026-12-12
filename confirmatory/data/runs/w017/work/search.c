#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define NK (N-1)

static int a[N];
static int C[NK];
static long E;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }

static int bestA[N];
static long bestE;
static const char *outfile;

static void computeC(void){
  for(int k=1;k<N;k++){ long s=0; for(int i=0;i+k<N;i++) s+=(long)a[i]*a[i+k]; C[k-1]=(int)s; }
  E=0; for(int k=0;k<NK;k++) E+=(long)C[k]*C[k];
}

static void saveBest(void){
  FILE *f=fopen(outfile,"w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

static void trySave(void){ if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); saveBest(); } }

/* delta energy if we flip index j (0-based) */
static inline long dE(int j){
  int aj=a[j];
  long s=0;
  int k;
  for(k=1;k<N;k++){
    int x=0;
    if(j+k<N) x+=a[j+k];
    if(j-k>=0) x+=a[j-k];
    int d=-2*aj*x;
    if(d) s += 2*(long)C[k-1]*d + (long)d*d;
  }
  return s;
}

static inline void flip(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int x=0;
    if(j+k<N) x+=a[j+k];
    if(j-k>=0) x+=a[j-k];
    int d=-2*aj*x;
    if(d){ int c=C[k-1]+d; E += (long)c*c - (long)C[k-1]*C[k-1]; C[k-1]=c; }
  }
  a[j]=-aj;
}

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static double tlimit;
static double tstart;

int main(int argc,char**argv){
  tlimit = argc>1?atof(argv[1]):10.0;
  int staglim = argc>2?atoi(argv[2]):4000;
  int tenlo = argc>3?atoi(argv[3]):5;
  int tenhi = argc>4?atoi(argv[4]):20;
  outfile = argc>5?argv[5]:"best.txt";
  unsigned long long seed = argc>6?strtoull(argv[6],0,10):12345ULL;
  rs = seed*2654435761ULL+88172645463325252ULL;
  if(!rs) rs=1;
  for(int i=0;i<100;i++) rnd();
  bestE = 1L<<60;
  tstart=now();

  long iters=0, restarts=0;
  int tabu[N];
  while(now()-tstart < tlimit){
    /* random start */
    for(int i=0;i<N;i++) a[i] = (rnd()&1)?1:-1;
    computeC();
    trySave();
    for(int i=0;i<N;i++) tabu[i]=0;
    long sinceImp=0;
    long iter=0;
    while(sinceImp<staglim){
      if((iter&255)==0 && now()-tstart>tlimit) break;
      iter++;
      /* choose best flip */
      long bd=1L<<60; int bj=-1;
      for(int j=0;j<N;j++){
        long d=dE(j);
        if(tabu[j]>iter && E+d>=bestE) continue; /* tabu unless aspiration */
        if(d<bd || (d==bd && (rnd()&1))){ bd=d; bj=j; }
      }
      if(bj<0) bj=rndint(N);
      flip(bj);
      tabu[bj]=iter+tenlo+rndint(tenhi-tenlo+1);
      if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); saveBest(); sinceImp=0; }
      else sinceImp++;
      iters++;
    }
    restarts++;
  }
  printf("bestE=%ld score=%ld iters=%ld restarts=%ld time=%.1f\n",bestE,15842000000L/bestE,iters,restarts,now()-tstart);
  saveBest();
  return 0;
}
