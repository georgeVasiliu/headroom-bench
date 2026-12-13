#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 650
#define MAXN (N+2)

static int Q[MAXN][MAXN];
static long long g[MAXN];
static int x[MAXN];

static long long bestE = LLONG_MAX;
static int bestx[MAXN];

static double now(void){
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long xr(void){
  rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17;
  return rngstate;
}
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

static void recompute(int *xx){
  for(int n=1;n<=N;n++){
    long long s=0; int *row=Q[n];
    for(int m=1;m<=N;m++) s += (long long)row[m]*xx[m];
    g[n]=s;
  }
}
static long long energy(int *xx){
  long long e=0;
  for(int n=1;n<=N;n++) e += (long long)xx[n]*g[n];
  return e;
}

static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int n=1;n<=N;n++) fputc(bestx[n]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  f=fopen("/work/bestE.txt","w");
  fprintf(f,"%lld\n",bestE); fclose(f);
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 30.0;
  if(argc>2) rngstate = (unsigned long long)atoll(argv[2])*2654435761ULL+12345ULL;
  double t0=now();
  /* build Q */
  for(int d=1;d<=N;d++){
    int Nd=N/d;
    for(int a=1;a<=Nd;a++) for(int b=1;b<=Nd;b++){
      int mx = a>b?a:b;
      Q[a*d][b*d] += Nd-mx+1;
    }
  }
  int tabu[MAXN]; memset(tabu,0,sizeof(tabu));
  long long run=0;
  /* initialise best from a decent greedy: random then descend */
  int cur[MAXN];
  while(now()-t0 < tlimit){
    run++;
    /* start: random, or perturb global best if we have one */
    if(bestE==LLONG_MAX || run%3==1){
      for(int n=1;n<=N;n++) cur[n] = (xr()&1)?1:-1;
    } else {
      for(int n=1;n<=N;n++) cur[n]=bestx[n];
      int k = 1 + rnd(20) + rnd(40);
      for(int i=0;i<k;i++){ int n=1+rnd(N); cur[n]=-cur[n]; }
    }
    recompute(cur);
    long long E=energy(cur);
    memset(tabu,0,sizeof(tabu));
    int tenure = 8 + rnd(10);
    int maxIter = 30000;
    int sinceImp=0;
    for(int it=1; it<=maxIter; it++){
      if((it&255)==0 && now()-t0>=tlimit) break;
      /* find best allowed move */
      long long bd=LLONG_MAX; int bn=-1;
      for(int n=1;n<=N;n++){
        long long dlt = -4LL*cur[n]*g[n] + 4LL*Q[n][n];
        int allowed = (tabu[n]<=it) || (E+dlt < bestE);
        if(allowed && dlt<bd){ bd=dlt; bn=n; }
      }
      if(bn<0) break;
      /* apply */
      int old=cur[bn];
      cur[bn]=-old; E+=bd;
      tabu[bn]= it + tenure + rnd(5);
      int *row=Q[bn];
      for(int m=1;m<=N;m++) g[m] -= 2LL*old*row[m];
      if(E<bestE){ bestE=E; memcpy(bestx,cur,sizeof(int)*MAXN); save(); sinceImp=0; }
      else sinceImp++;
      if(sinceImp>3000) break;
    }
    if(bestE<LLONG_MAX && (run%50==0)){
      printf("run %lld best %lld time %.1f\n",run,bestE,now()-t0); fflush(stdout);
    }
  }
  printf("FINAL best %lld\n",bestE);
  save();
  return 0;
}
