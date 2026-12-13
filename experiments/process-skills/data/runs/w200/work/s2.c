#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
#define OFF N
static int ap[3*N+8];
static int C[N+2];
static long E;
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int ri(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double r01(){ return (xr()>>11)*(1.0/9007199254740992.0);}
#define A(i) ap[(i)+OFF]
static void computeC(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=A(i)*A(i+k); C[k]=c; E+=(long)c*c; } }
static inline int deltaFlip(int j){
  int s=0; int aj=A(j);
  for(int k=1;k<N;k++){ int d=A(j-k)+A(j+k); int dk=-2*aj*d; s+= 2*C[k]*dk + dk*dk; }
  return s;
}
static inline void doFlip(int j,int dE){
  int aj=A(j);
  for(int k=1;k<N;k++){ int d=A(j-k)+A(j+k); C[k]+= -2*aj*d; }
  A(j)=-aj; E+=dE;
}
static int LEG[179];
static void mkLegendre(){ int p=179; LEG[0]=1; for(int x=1;x<p;x++){ long v=1; for(int e=0;e<(p-1)/2;e++) v=(v*x)%p; LEG[x]=(v==1)?1:-1; } }
static long bestE=1L<<60; static int best[N+1];
static int dEarr[N+2]; static long tabuUntil[N+2];
static void noteBest(){ if(E<bestE){bestE=E; for(int i=1;i<=N;i++) best[i]=A(i);} }
static void setSeq(int*src){ memset(ap,0,sizeof(ap)); for(int i=1;i<=N;i++) A(i)=src[i]; }
static void tabuRun(long iters, clock_t t0, double tl){
  for(int i=1;i<=N;i++) tabuUntil[i]=0;
  long it=0;
  while(it<iters){
    if((it&255)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>=tl) return; }
    int bd=1<<30; int bj=-1;
    for(int j=1;j<=N;j++){ int d=deltaFlip(j); dEarr[j]=d;
      if(it>=tabuUntil[j] || E+d<bestE){ if(d<bd){bd=d;bj=j;} } }
    if(bj<0){ for(int j=1;j<=N;j++) if(dEarr[j]<bd){bd=dEarr[j];bj=j;} }
    doFlip(bj,bd); it++;
    tabuUntil[bj]=it+8+ri(12);
    noteBest();
  }
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):5.0;
  rs=argc>2?strtoull(argv[2],0,10):88172645463325252ULL; if(!rs)rs=12345;
  int q=argc>3?atoi(argv[3]):5;   // perturbation strength base
  long iters=argc>4?atol(argv[4]):3000;
  mkLegendre();
  clock_t t0=clock();
  // seed: best legendre window over all rotations, head and tail
  {int tmp[N+1]; for(int rot=0;rot<179;rot++)for(int md=0;md<2;md++){
     for(int i=0;i<N;i++) tmp[i+1]=LEG[(rot+i+md)%179];
     setSeq(tmp); computeC(); noteBest(); } }
  int cur[N+1]; memcpy(cur,best,sizeof(cur)); long curE=bestE;
  long runs=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>=tl)break;
    int tmp[N+1]; memcpy(tmp,cur,sizeof(tmp));
    int np=q+ri(q+1);
    for(int t=0;t<np;t++) tmp[1+ri(N)]*=-1;
    setSeq(tmp); computeC(); noteBest();
    long e0=E;
    tabuRun(iters,t0,tl);
    runs++;
    if(E<=curE){ memcpy(cur,bestE<=E?best:best, sizeof(cur)); /*placeholder*/ }
    // accept if result of run (recorded via bestE tracking) improved curE
    if(bestE<=curE){ memcpy(cur,best,sizeof(cur)); curE=bestE; }
  }
  printf("bestE %ld runs %ld time %.2f\n",bestE,runs,(double)(clock()-t0)/CLOCKS_PER_SEC);
  FILE*f=fopen("best_a.txt","w"); for(int i=1;i<=N;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
