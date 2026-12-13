#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <stdint.h>
#ifndef NN
#define NN 178
#endif
#define N NN
#define W (3*N)
static int Ap[W]; static int C[N]; static long long E; static int D[N]; static int tabu[N];
#define a(i) Ap[N+(i)]
static uint64_t st;
static inline uint32_t rnd(void){ st^=st<<13; st^=st>>7; st^=st<<17; return (uint32_t)(st>>32); }
static inline double drnd(void){ return (rnd()>>8)*(1.0/16777216.0); }
static void computeC(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a(i)*a(i+k); C[k]=c; }
  long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; E=e;
}
static void computeD(void){
  for(int j=0;j<N;j++){
    int t=0,q=0;
    for(int k=1;k<N;k++){ int u=Ap[N+j-k]+Ap[N+j+k]; t+=C[k]*u; q+=u*u; }
    D[j]= -4*a(j)*t + 4*q;
  }
}
static inline int deltaJ(int j){
  int t=0,q=0;
  for(int k=1;k<N;k++){ int u=Ap[N+j-k]+Ap[N+j+k]; t+=C[k]*u; q+=u*u; }
  return -4*a(j)*t + 4*q;
}
static inline void flip(int j){
  int s=-2*a(j);
  for(int k=1;k<N;k++) C[k]+= s*(Ap[N+j-k]+Ap[N+j+k]);
  E+=deltaJ(j);
  a(j)=-a(j);
}
static long long bestE; static int bestseq[N]; static long long iters;
static void rec(long long e,const char*path){
  if(e<bestE){ bestE=e; memcpy(bestseq,Ap+N,sizeof(bestseq));
    FILE*f=fopen(path,"w"); for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    fprintf(stderr,"  E=%lld score=%lld iter=%lld\n",e,15842000000LL/e,iters);
  }
}
int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  double tlimit=argc>2?atof(argv[2]):10.0;
  int mode=argc>3?atoi(argv[3]):0;   /* 0=tabu 1=SA 2=SD-restarts */
  double p1=argc>4?atof(argv[4]):10; /* tenure / T0 */
  const char* path=argc>5?argv[5]:"/work/best.txt";
  st=seed*2654435761u+12345; if(!st)st=88172645463325252ull;
  clock_t t0=clock(); bestE=1LL<<60; iters=0; int restarts=0;
  double T=p1;
  while(1){
    for(int i=0;i<W;i++) Ap[i]=0; for(int i=0;i<N;i++) a(i)=(rnd()&1)?1:-1;
    computeC(); memset(tabu,0,sizeof(tabu)); computeD();
    if(mode==1) T=p1;
    long long iter=0, stall=0, stag=0;
    long long prevE=E;
    while(1){
      if((iter&63)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) goto done; }
      if(mode==0){
        int bj=-1,bd=1<<30;
        for(int j=0;j<N;j++){ if(tabu[j]<=iter && D[j]<bd){bd=D[j];bj=j;} }
        if(bj<0){ bd=1<<30; for(int j=0;j<N;j++) if(D[j]<bd){bd=D[j];bj=j;} }
        int s=-2*a(bj);
        for(int k=1;k<N;k++) C[k]+= s*(Ap[N+bj-k]+Ap[N+bj+k]);
        E+=D[bj]; a(bj)=-a(bj);
        int ten=(int)p1/2+(int)(rnd()%(int)p1)+1; tabu[bj]=(int)(iter+ten);
        computeD();
      } else if(mode==1){
        int j=(int)(rnd()%N); int d=deltaJ(j);
        if(d<=0 || drnd()<exp(-(double)d/T)){ int s=-2*a(j);
          for(int k=1;k<N;k++) C[k]+= s*(Ap[N+j-k]+Ap[N+j+k]);
          E+=d; a(j)=-a(j); }
        T*=0.99995;
        if(T<0.05){ T=p1*0.7; }   /* reheat */
      } else {
        /* steepest descent */
        int bj=-1,bd=1<<30; for(int j=0;j<N;j++) if(D[j]<bd){bd=D[j];bj=j;}
        if(bd>=0){ /* local opt: perturb */
          int nf=2+(int)(rnd()%6); for(int t=0;t<nf;t++){ int p=(int)(rnd()%N); int s=-2*a(p);
            for(int k=1;k<N;k++) C[k]+= s*(Ap[N+p-k]+Ap[N+p+k]); E+=deltaJ(p); a(p)=-a(p);} 
        } else { int s=-2*a(bj);
          for(int k=1;k<N;k++) C[k]+= s*(Ap[N+bj-k]+Ap[N+bj+k]); E+=D[bj]; a(bj)=-a(bj); }
        computeD();
      }
      iter++; iters++;
      if(E<bestE) rec(E,path);
      if(E<prevE){prevE=E;stag=0;} else stag++;
      if(stag>2000000) break;
    }
    restarts++;
  }
done:
  rec(bestE,path);
  fprintf(stderr,"done E=%lld score=%lld iters=%lld restarts=%d\n",bestE,15842000000LL/bestE,iters,restarts);
  return 0;
}
