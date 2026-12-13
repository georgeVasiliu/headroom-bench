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
static void savebest(void){ FILE*f=fopen("best_sk.txt","w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void setskew(int i0,int v){ a[i0]=v; a[178-i0]= ((i0+1)%2)? v : -v; }
/* (-1)^(i+1) with 1-based i=i0+1 : i odd -> +, i even -> - */
static double elapsed(clock_t t0){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  double tl=argc>2?atof(argv[2]):8.0;
  int tenlo=argc>3?atoi(argv[3]):3, tenhi=argc>4?atoi(argv[4]):12;
  long long stag=argc>5?atoll(argv[5]):50000;
  int pert=argc>6?atoi(argv[6]):0;
  rs=seed*2654435761ULL+88172645463325252ULL; for(int i=0;i<64;i++) rnd();
  clock_t t0=clock(); bestE=1<<30;
  static int tabu[M];
  long long iter=0;
  while(elapsed(t0)<tl){
    if(pert>0 && bestE<(1<<29)){ memcpy(a,besta,sizeof(a)); for(int t=0;t<pert;t++){int p=rnd()%M; a[p]=-a[p]; a[178-p]=-a[178-p];} }
    else { for(int i=0;i<M;i++) setskew(i,(rnd()&1)?1:-1); }
    memset(bb,0,sizeof(bb)); for(int i=0;i<N;i++) B[i]=a[i];
    compute_all(); memset(tabu,0,sizeof(tabu));
    long long it=0,noimp=0;
    while(noimp<stag && elapsed(t0)<tl){
      it++; iter++;
      int bi=-1,bd=0;
      for(int i=0;i<M;i++){
        if(tabu[i]>it) continue;
        int j=178-i;
        int Esv=E;
        int d1=deltaE(i); apply(i,d1); int d2=deltaE(j); apply(j,d2); int d=d1+d2;
        apply(j,d2); apply(i,d1); E=Esv;
        if(bi<0||d<bd){bd=d;bi=i;}
      }
      if(bi<0) bi=rnd()%M;
      int j=178-bi; int d1=deltaE(bi); apply(bi,d1); int d2=deltaE(j); apply(j,d2);
      tabu[bi]=it+tenlo+(rnd()%(tenhi-tenlo+1));
      if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); savebest(); noimp=0;
        fprintf(stderr,"it %lld E %d sc %lld t %.1f\n",iter,bestE,15842000000LL/bestE,elapsed(t0)); }
      else noimp++;
    }
  }
  printf("skew best E %d score %lld flips %lld\n",bestE,15842000000LL/bestE,iter);
}
