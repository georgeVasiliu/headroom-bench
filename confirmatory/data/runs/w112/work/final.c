#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define M 89
static int a[N];
static int bb[4*N+4];
#define B (bb+2*N)
static int C[N];
static int E;
static int besta[N]; static int bestE;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double elapsed(clock_t t0){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
static void compute_all(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; C[k]=s; }
  E=0; for(int k=1;k<N;k++) E+=C[k]*C[k];
}
static inline int deltaE(int i){
  int ai=B[i]; int dE=0;
  for(int k=1;k<N;k++){ int v=B[i+k]+B[i-k]; dE += v*v - ai*C[k]*v; }
  return 4*dE;
}
static inline void apply(int i,int d){
  int ai=B[i];
  for(int k=1;k<N;k++){ int v=B[i+k]+B[i-k]; C[k] -= 2*ai*v; }
  B[i]=-ai; a[i]=-ai; E+=d;
}
static void savebest(void){ FILE*f=fopen("best.txt","w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static long long totalflips=0;
static clock_t T0;
static void record(void){
  if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); savebest();
    fprintf(stderr,"E %d sc %lld t %.1f\n",bestE,15842000000LL/bestE,elapsed(T0)); }
}
static void setskew(int i0,int v){ a[i0]=v; a[178-i0]= ((i0+1)%2)? v : -v; }
/* free TS: best improvement over single flips */
static void run_free(double tend,long long stag,int pert,int tenlo,int tenhi){
  static int tabu[N];
  while(elapsed(T0)<tend){
    if(pert>0 && bestE<(1<<29)){ memcpy(a,besta,sizeof(a)); for(int t=0;t<pert;t++){int p=rnd()%N;a[p]=-a[p];} }
    else for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    memset(bb,0,sizeof(bb)); for(int i=0;i<N;i++) B[i]=a[i];
    compute_all(); record(); memset(tabu,0,sizeof(tabu));
    long long it=0,noimp=0;
    while(noimp<stag && elapsed(T0)<tend){
      it++; totalflips++;
      int bi=-1,bd=0;
      for(int i=0;i<N;i++){ if(tabu[i]>it) continue; int d=deltaE(i); if(bi<0||d<bd){bd=d;bi=i;} }
      if(bi<0) bi=rnd()%N, bd=deltaE(bi);
      apply(bi,bd);
      tabu[bi]=it+tenlo+(rnd()%(tenhi-tenlo+1));
      if(E<bestE){ record(); noimp=0; } else noimp++;
    }
  }
}
/* skew TS: best improvement over double flips (i, 178-i) */
static void run_skew(double tend,long long stag,int pert,int tenlo,int tenhi){
  static int tabu[M];
  while(elapsed(T0)<tend){
    if(pert>0 && bestE<(1<<29)){ memcpy(a,besta,sizeof(a)); for(int t=0;t<pert;t++){int p=rnd()%M; a[p]=-a[p]; a[178-p]=-a[178-p];} }
    else for(int i=0;i<M;i++) setskew(i,(rnd()&1)?1:-1);
    memset(bb,0,sizeof(bb)); for(int i=0;i<N;i++) B[i]=a[i];
    compute_all(); record(); memset(tabu,0,sizeof(tabu));
    long long it=0,noimp=0;
    while(noimp<stag && elapsed(T0)<tend){
      it++; totalflips++;
      int bi=-1,bd=0;
      for(int i=0;i<M;i++){
        if(tabu[i]>it) continue;
        int j=178-i, Esv=E;
        int d1=deltaE(i); apply(i,d1); int d2=deltaE(j); apply(j,d2); int d=d1+d2;
        apply(j,d2); apply(i,d1); E=Esv;
        if(bi<0||d<bd){bd=d;bi=i;}
      }
      if(bi<0) bi=rnd()%M;
      int j=178-bi; int d1=deltaE(bi); apply(bi,d1); int d2=deltaE(j); apply(j,d2);
      tabu[bi]=it+tenlo+(rnd()%(tenhi-tenlo+1));
      if(E<bestE){ record(); noimp=0; } else noimp++;
    }
  }
}
int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  double tl=argc>2?atof(argv[2]):100.0;
  rs=seed*2654435761ULL+88172645463325252ULL; for(int i=0;i<64;i++) rnd();
  T0=clock(); bestE=1<<30;
  double t=0; int phase=0;
  while(t<tl){
    double end=t+12.0; if(end>tl) end=tl;
    switch(phase%5){
      case 0: run_free(end,30000,0,3,12); break;
      case 1: run_free(end,60000,20,3,12); break;
      case 2: run_skew(end,30000,0,3,12); break;
      case 3: run_free(end,15000,0,2,8); break;
      case 4: run_skew(end,60000,12,3,12); break;
    }
    fprintf(stderr,"-- phase %d done t %.1f bestE %d\n",phase%5,elapsed(T0),bestE);
    t=elapsed(T0); phase++;
  }
  printf("FINAL best E %d score %lld flips %lld\n",bestE,15842000000LL/bestE,totalflips);
}
