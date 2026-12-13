#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define NMAX 256
static int n = 178;
static int a[NMAX];
static int C[NMAX];
static long long E;
static long long bestE;
static int bestSeq[NMAX];
static int tabu[NMAX];
static long long delta[NMAX];

static uint64_t rs = 88172645463325252ULL;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr() % (uint64_t)m); }

static void full_eval(void){
  E=0;
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; }
}

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  if(!f) return;
  for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  double seconds = argc>1? atof(argv[1]):10.0;
  if(argc>2) rs = strtoull(argv[2],0,10)*6364136223846793005ULL + 1442695040888963407ULL;
  const char*out = argc>3? argv[3]:"best.txt";
  int noImpParam = argc>4? atoi(argv[4]) : 2000;
  int tenParam   = argc>5? atoi(argv[5]) : 0;
  bestE = 1LL<<60;
  FILE*f=fopen(out,"r");
  if(f){ char buf[NMAX+10]; if(fscanf(f,"%s",buf)==1 && (int)strlen(buf)==n){ for(int i=0;i<n;i++) a[i]= buf[i]=='+'?1:-1; full_eval(); if(E<bestE){bestE=E; memcpy(bestSeq,a,sizeof(int)*n);} } fclose(f);}
  clock_t t0=clock();
  long long iters=0, restarts=0;
  int tenureBase = tenParam>0? tenParam : n/10;
  if(tenureBase<3) tenureBase=3;
  while( (double)(clock()-t0)/CLOCKS_PER_SEC < seconds ){
     restarts++;
     if(bestE < (1LL<<60) && (xr()&1)) {
        memcpy(a,bestSeq,sizeof(int)*n);
        int k = 1 + rnd(n/4 + 1);
        for(int j=0;j<k;j++){ int p=rnd(n); a[p]=-a[p]; }
     } else {
        for(int i=0;i<n;i++) a[i]= (xr()&1)?1:-1;
     }
     full_eval();
     for(int i=0;i<n;i++) tabu[i]=0;
     long long runBest=E; int lastImp=0;
     for(int it=1;;it++){
        for(int i=0;i<n;i++){
           int ai=a[i]; long long d=0;
           for(int k=1;k<n;k++){
              int s=0; int jp=i+k, jm=i-k;
              if(jp<n) s+=a[jp];
              if(jm>=0) s+=a[jm];
              int dC=-2*ai*s;
              d += 2*(long long)C[k]*dC + (long long)dC*dC;
           }
           delta[i]=d;
        }
        int bi=-1; long long bd=0;
        for(int i=0;i<n;i++){
           if(tabu[i]>it && E+delta[i] >= bestE) continue;
           if(bi<0 || delta[i]<bd || (delta[i]==bd && (xr()&1))){ bi=i; bd=delta[i]; }
        }
        if(bi<0) bi = rnd(n);
        int ai=a[bi];
        for(int k=1;k<n;k++){ int s=0; int jp=bi+k,jm=bi-k; if(jp<n)s+=a[jp]; if(jm>=0)s+=a[jm]; C[k]+= -2*ai*s; }
        a[bi]=-ai;
        E+=delta[bi];
        tabu[bi]= it + tenureBase + rnd(tenureBase+1);
        iters++;
        if(E<runBest){ runBest=E; lastImp=it; }
        if(E<bestE){ bestE=E; memcpy(bestSeq,a,sizeof(int)*n); save(out);
           fprintf(stderr,"E=%lld it=%d restart=%lld t=%.1f\n",bestE,it,restarts,(double)(clock()-t0)/CLOCKS_PER_SEC); }
        if(it-lastImp>noImpParam) break;
     }
  }
  fprintf(stderr,"iters=%lld restarts=%lld bestE=%lld\n",iters,restarts,bestE);
  if(bestE < (1LL<<60)){ memcpy(a,bestSeq,sizeof(int)*n); save(out); }
  return 0;
}
