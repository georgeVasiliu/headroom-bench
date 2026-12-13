#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 178
static int a[N];
static int bb[4*N+4];
#define B (bb+2*N)
static int C[N];
static int E;
static int besta[N]; static int bestE;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double EXPT[4096];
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
static void savebest(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static double elapsed(clock_t t0){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
/* steepest descent to local optimum */
static void descend(void){
  for(;;){ int bi=-1,bd=0;
    for(int i=0;i<N;i++){ int d=deltaE(i); if(d<bd){bd=d;bi=i;} }
    if(bi<0) break; apply(bi,bd); }
}
int main(int argc,char**argv){
  int mode=argc>1?atoi(argv[1]):1;
  long long seed=argc>2?atoll(argv[2]):1;
  double tl=argc>3?atof(argv[3]):8.0;
  int tenlo=argc>4?atoi(argv[4]):8, tenhi=argc>5?atoi(argv[5]):16;
  long long stag=argc>6?atoll(argv[6]):3000000;
  int pert=argc>7?atoi(argv[7]):10;
  rs=seed*2654435761ULL+88172645463325252ULL; for(int i=0;i<64;i++) rnd();
  for(int i=0;i<4096;i++) EXPT[i]=exp(-(double)i*20.0/4095.0);
  clock_t t0=clock(); bestE=1<<30;
  static int tabu[N];
  long long iter=0;
  char fn[64]; sprintf(fn,"best_m%d.txt",mode);
  while(elapsed(t0)<tl){
    if(pert>0 && bestE<(1<<29)){ memcpy(a,besta,sizeof(a)); for(int t=0;t<pert;t++){int p=rnd()%N;a[p]=-a[p];} }
    else for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    memset(bb,0,sizeof(bb)); for(int i=0;i<N;i++) B[i]=a[i];
    compute_all(); memset(tabu,0,sizeof(tabu));
    long long it=0,noimp=0;
    while(noimp<stag && elapsed(t0)<tl){
      it++; iter++;
      int bi=-1,bd=0;
      if(mode==1){ /* random non-tabu flip, accept always */
        for(int tries=0;tries<40;tries++){ int i=rnd()%N; if(tabu[i]<=it){bi=i;break;} }
        if(bi<0) bi=rnd()%N;
        bd=deltaE(bi);
      } else if(mode==2){ /* SA metropolis, random flip */
        int i=rnd()%N; int d=deltaE(i); double prog=elapsed(t0)/tl;
        double T=50.0*pow(0.02/50.0,prog);
        if(d<=0) {bi=i;bd=d;}
        else { double x=d/T; if(x<20.0){int idx=(int)(x*4095.0/20.0); if((double)(rnd()>>11)/9007199254740992.0<EXPT[idx]){bi=i;bd=d;}}}
        if(bi<0){noimp++;continue;}
      } else { /* mode 3: best of k random */
        int k=8;
        for(int t=0;t<k;t++){ int i=rnd()%N; if(tabu[i]>it) continue; int d=deltaE(i); if(bi<0||d<bd){bd=d;bi=i;} }
        if(bi<0){noimp++;continue;}
      }
      apply(bi,bd);
      tabu[bi]=it+tenlo+(rnd()%(tenhi-tenlo+1));
      if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); savebest(fn); noimp=0;
        fprintf(stderr,"m%d it %lld E %d sc %lld t %.1f\n",mode,iter,bestE,15842000000LL/bestE,elapsed(t0)); }
      else noimp++;
    }
  }
  printf("mode %d best E %d score %lld flips %lld\n",mode,bestE,15842000000LL/bestE,iter);
}
