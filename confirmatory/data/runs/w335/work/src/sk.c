#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <stdint.h>
#ifndef NS
#define NS 179
#endif
#define M ((NS-1)/2)
#define W (3*NS)
static int Ap[W]; static int C[NS]; static long long E; static int D[M+1]; static int tabu[M+1];
static int mv_p[M+1], mv_q[M+1];
static uint64_t st;
static inline uint32_t rnd(void){ st^=st<<13; st^=st>>7; st^=st<<17; return (uint32_t)(st>>32); }
static void setup(void){
  for(int mv=0;mv<M;mv++){ int i=mv+1; mv_p[mv]=M-i; mv_q[mv]=M+i; }
  mv_p[M]=M; mv_q[M]=-1;
}
#define A(i) Ap[NS+(i)]
static void buildseq(int*v,int c){ /* v[0..M-1] -> v_i i=1..M ; c=center */
  for(int i=0;i<W;i++) Ap[i]=0;
  A(M)=c;
  for(int i=1;i<=M;i++){ A(M-i)=v[i-1]; A(M+i)= (i&1)? -v[i-1] : v[i-1]; }
}
static void computeC(void){
  for(int k=2;k<NS;k+=2){ int c=0; for(int i=0;i+k<NS;i++) c+=A(i)*A(i+k); C[k]=c; }
  long long e=0; for(int k=2;k<NS;k+=2) e+=(long long)C[k]*C[k]; E=e;
}
static inline int mvdelta(int mv){
  int p=mv_p[mv], q=mv_q[mv];
  int ap=A(p), aq=(q>=0)?A(q):0;
  int t=0;
  for(int k=2;k<NS;k+=2){
    int d=-2*ap*(A(p-k)+A(p+k));
    if(q>=0){ d+= -2*aq*(A(q-k)+A(q+k)); if(k==q-p) d+=4*ap*aq; }
    t+=2*C[k]*d+d*d;
  }
  return t;
}
static void computeD(void){ for(int mv=0;mv<=M;mv++) D[mv]=mvdelta(mv); }
static void applymv(int mv){
  int p=mv_p[mv], q=mv_q[mv];
  int ap=A(p), aq=(q>=0)?A(q):0;
  for(int k=2;k<NS;k+=2){
    int d=-2*ap*(A(p-k)+A(p+k));
    if(q>=0){ d+= -2*aq*(A(q-k)+A(q+k)); if(k==q-p) d+=4*ap*aq; }
    C[k]+=d;
  }
  E+=D[mv];
  A(p)=-ap; if(q>=0) A(q)=-aq;
}
static long long bestE; static int bestseq[NS]; static const char*PATH; static clock_t t0;
static inline double el(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
static void rec(void){
  if(E<bestE){ bestE=E; memcpy(bestseq,Ap+NS,sizeof(bestseq));
    FILE*f=fopen(PATH,"w"); for(int i=0;i<NS;i++) fputc(bestseq[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    fprintf(stderr,"  E=%lld iter\n"); }
}
int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  double tlimit=argc>2?atof(argv[2]):10.0;
  PATH=argc>3?argv[3]:"/work/sk.txt";
  int tenure=argc>4?atoi(argv[4]):12;
  setup(); st=seed*2654435761u+12345; if(!st)st=88172645463325252ull;
  t0=clock(); bestE=1LL<<60;
  int v[M], c; long long iters=0;
  while(el()<tlimit){
    for(int i=0;i<M;i++) v[i]=(rnd()&1)?1:-1; c=(rnd()&1)?1:-1;
    buildseq(v,c); computeC(); computeD(); memset(tabu,0,sizeof(tabu));
    long long iter=0;
    while(el()<tlimit){
      int bm=-1,bd=1<<30;
      for(int mv=0;mv<=M;mv++){ if(tabu[mv]<=iter && D[mv]<bd){bd=D[mv];bm=mv;} }
      if(bm<0){ bd=1<<30; for(int mv=0;mv<=M;mv++) if(D[mv]<bd){bd=D[mv];bm=mv;} }
      applymv(bm);
      int ten=tenure/2+(int)(rnd()%tenure)+1; tabu[bm]=(int)(iter+ten);
      computeD(); iter++; iters++;
      if(E<bestE){ bestE=E; memcpy(bestseq,Ap+NS,sizeof(bestseq));
        FILE*f=fopen(PATH,"w"); for(int i=0;i<NS;i++) fputc(bestseq[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
        fprintf(stderr,"  E=%lld iters=%lld\n",E,iters); }
      if(iter>2000000) break;
    }
  }
  fprintf(stderr,"done skew E=%lld iters=%lld\n",bestE,iters);
  return 0;
}
