#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N];
static int bb[4*N+4];
#define B (bb+2*N)
static int C[N];
static int E;
static int besta[N];
static int bestE;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void compute_all(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; C[k]=s; }
  E=0; for(int k=1;k<N;k++) E+=C[k]*C[k];
}
static inline int deltaE(int i){
  int ai=B[i]; int dE=0;
  for(int k=1;k<N;k++){ int v=B[i+k]+B[i-k]; dE += v*v - ai*C[k]*v; }
  return 4*dE;
}
static void apply(int i){
  int ai=B[i];
  for(int k=1;k<N;k++){ int v=B[i+k]+B[i-k]; C[k] -= 2*ai*v; }
  B[i]=-ai; a[i]=-ai;
  E=0; for(int k=1;k<N;k++) E+=C[k]*C[k];
}
static void savebest(void){
  FILE*f=fopen("best.txt","w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  double tl=argc>2?atof(argv[2]):30.0;
  int tenlo=argc>3?atoi(argv[3]):3, tenhi=argc>4?atoi(argv[4]):12;
  long long stag=argc>5?atoll(argv[5]):100000;
  int pert=argc>6?atoi(argv[6]):0;
  rs=seed*2654435761ULL+88172645463325252ULL; for(int i=0;i<64;i++) rnd();
  clock_t t0=clock();
  bestE=1<<30;
  static int tabu[N];
  long long iter=0;
  while(1){
    if(pert>0 && bestE<(1<<29)){
      memcpy(a,besta,sizeof(a));
      for(int t=0;t<pert;t++){ int p=rnd()%N; a[p]=-a[p]; }
    } else {
      for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    }
    memset(bb,0,sizeof(bb)); for(int i=0;i<N;i++) B[i]=a[i];
    compute_all(); memset(tabu,0,sizeof(tabu));
    long long it=0,noimp=0;
    while(noimp<stag){
      it++; iter++;
      int bi=-1; int bd=1<<30;
      for(int i=0;i<N;i++){
        if(tabu[i]>it) continue;
        int d=deltaE(i);
        if(d<bd){bd=d;bi=i;}
      }
      if(bi<0) bi=rnd()%N;
      apply(bi);
      tabu[bi]=it+tenlo+(rnd()%(tenhi-tenlo+1));
      if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); savebest(); noimp=0;
        fprintf(stderr,"it %lld E %d score %lld t %.1f\n",iter,bestE,15842000000LL/bestE,(double)(clock()-t0)/CLOCKS_PER_SEC);}
      else noimp++;
    }
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl) break;
  }
  printf("best E %d score %lld\n",bestE,15842000000LL/bestE);
}
