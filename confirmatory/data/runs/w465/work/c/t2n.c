#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#ifndef N
#define N 178
#endif
static int a[N+1];
static int p[3*N+4];
static int C[N];
static long long E;
static unsigned rs = 12345u;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs; }

static void recompute(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; }
  for(int i=1;i<=N;i++) p[N+i]=a[i];
}
static inline int deltaE(int i){
  const int *pp = p + N + i;
  int ai=a[i]; int s=0;
  for(int k=1;k<N;k++){
    int t = pp[k] + pp[-k];
    int dc = -2*ai*t;
    s += 2*C[k]*dc + dc*dc;
  }
  return s;
}
static void do_flip(int i){
  int ai=a[i];
  const int *pp = p + N + i;
  for(int k=1;k<N;k++){
    int t = pp[k] + pp[-k];
    int dc = -2*ai*t;
    E += 2*(long long)C[k]*dc + (long long)dc*dc;
    C[k]+=dc;
  }
  a[i]=-ai; p[N+i]=-ai;
}

int main(int argc,char**argv){
  double tlim = atof(argv[1]);
  rs = (unsigned)strtoul(argv[2],0,10);
  int tenureMin = atoi(argv[3]);
  int tenureMax = atoi(argv[4]);
  long long stag = atoll(argv[5]);
  int mode = argc>6? atoi(argv[6]) : 0; /* 0 = restart random, 1 = restart from best+perturb */
  clock_t t0=clock();
  long long bestE = (long long)1<<62;
  static int best[N+1];
  static int tabu[N+1];
  long long iters=0, restarts=0;
  /* initial random */
  for(int i=1;i<=N;i++) a[i] = (rnd()&1)?1:-1;
  recompute();
  long long curE=E, localBest=E, lastImp=0;
  for(int i=1;i<=N;i++) tabu[i]=0;
  for(long long it=1;;it++){
    if((it&511)==0){
      if((double)(clock()-t0)/CLOCKS_PER_SEC > tlim) break;
    }
    int bi=-1; long long bv=(long long)1<<62;
    for(int i=1;i<=N;i++){
      int d=deltaE(i);
      if(tabu[i]>it && curE+d>=localBest) continue;
      if(d<bv){ bv=d; bi=i; }
    }
    if(bi<0){
      bi = 1 + (int)(rnd()%N);
    }
    do_flip(bi); curE=E;
    tabu[bi]= (int)(it + tenureMin + (int)(rnd()%(unsigned)(tenureMax-tenureMin+1)));
    iters++;
    if(curE<localBest){ localBest=curE; lastImp=it; }
    if(curE<bestE){
      bestE=curE; for(int i=1;i<=N;i++) best[i]=a[i];
      fprintf(stderr,"it=%lld E=%lld score=%lld\n", iters, bestE, 15842000000LL/bestE);
      FILE*f=fopen("/work/best.txt","w");
      for(int i=1;i<=N;i++) fputc(best[i]>0?'+':'-',f);
      fputc('\n',f); fclose(f);
    }
    if(it-lastImp>stag){
      restarts++;
      if(mode==1 && bestE<((long long)1<<62)){
        for(int i=1;i<=N;i++) a[i]=best[i];
        int flips = 1 + (int)(rnd()%8);
        for(int q=0;q<flips;q++){ int i=1+(int)(rnd()%N); a[i]=-a[i]; }
        recompute();
      } else {
        for(int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
        recompute();
      }
      curE=E; localBest=E; lastImp=it;
      for(int i=1;i<=N;i++) tabu[i]=0;
    }
  }
  printf("E=%lld score=%lld iters=%lld restarts=%lld\n",bestE,15842000000LL/bestE,iters,restarts);
  return 0;
}
