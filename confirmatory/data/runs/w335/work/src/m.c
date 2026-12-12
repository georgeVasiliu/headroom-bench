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
#define POP 16
static int Ap[W]; static int C[N]; static long long E; static int D[N]; static int tabu[N];
#define a(i) Ap[N+(i)]
static uint64_t st;
static inline uint32_t rnd(void){ st^=st<<13; st^=st>>7; st^=st<<17; return (uint32_t)(st>>32); }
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
static inline void doflip(int j,int d){
  int s=-2*a(j);
  for(int k=1;k<N;k++) C[k]+= s*(Ap[N+j-k]+Ap[N+j+k]);
  E+=d; a(j)=-a(j);
}
static void loadseq(const int*s){ for(int i=0;i<W;i++) Ap[i]=0; for(int i=0;i<N;i++) a(i)=s[i]; computeC(); }
static long long bestE; static int bestseq[N]; static long long iters; static const char* PATH;
static void rec(long long e){
  if(e<bestE){ bestE=e; memcpy(bestseq,Ap+N,sizeof(bestseq));
    FILE*f=fopen(PATH,"w"); for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    fprintf(stderr,"  E=%lld score=%lld iter=%lld\n",e,15842000000LL/e,iters);
  }
}
static clock_t t0;
static inline double el(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
/* cheap first-improvement descent from current state */
static void descent(int stopK){
  int fails=0;
  while(fails<stopK){
    int j=(int)(rnd()%N); int d=deltaJ(j); iters++;
    if(d<0){ doflip(j,d); fails=0; } else fails++;
  }
  if(E<bestE) rec(E);
}
/* tabu local search, returns best E found; leaves Ap at best */
static long long tabuLS(int moves, int tenure, int*outseq){
  computeD(); memset(tabu,0,sizeof(tabu));
  long long bestl=E; int bseq[N]; memcpy(bseq,Ap+N,sizeof(bseq));
  long long iter=0;
  while(iter<moves){
    int bj=-1,bd=1<<30;
    for(int j=0;j<N;j++){ if(tabu[j]<=iter && D[j]<bd){bd=D[j];bj=j;} }
    if(bj<0){ bd=1<<30; for(int j=0;j<N;j++) if(D[j]<bd){bd=D[j];bj=j;} }
    int s=-2*a(bj);
    for(int k=1;k<N;k++) C[k]+= s*(Ap[N+bj-k]+Ap[N+bj+k]);
    E+=D[bj]; a(bj)=-a(bj);
    int ten=tenure/2+(int)(rnd()%tenure)+1; tabu[bj]=(int)(iter+ten);
    computeD(); iter++; iters++;
    if(E<bestl){ bestl=E; memcpy(bseq,Ap+N,sizeof(bseq)); if(E<bestE) rec(E); }
  }
  loadseq(bseq); memcpy(outseq,bseq,sizeof(bseq));
  return bestl;
}
int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  double tlimit=argc>2?atof(argv[2]):10.0;
  PATH=argc>3?argv[3]:"/work/best.txt";
  const char* startf=argc>4?argv[4]:"";
  double polishFrac=argc>5?atof(argv[5]):0.25;
  st=seed*2654435761u+12345; if(!st)st=88172645463325252ull;
  t0=clock(); bestE=1LL<<60; iters=0;
  int seedseq[N]; int haveseed=0;
  if(startf[0]){ FILE*f=fopen(startf,"r"); if(f){ int n=0,ch; while((ch=fgetc(f))!=EOF&&n<N){ if(ch=='+') seedseq[n++]=1; else if(ch=='-') seedseq[n++]=-1; } fclose(f); if(n==N) haveseed=1; } }
  static int pop[POP][N]; static long long pE[POP];
  int stopK=4*N;
  for(int p=0;p<POP;p++){
    if(p==0&&haveseed){ loadseq(seedseq); }
    else { for(int i=0;i<W;i++) Ap[i]=0; for(int i=0;i<N;i++) a(i)=(rnd()&1)?1:-1; computeC(); }
    descent(stopK);
    memcpy(pop[p],Ap+N,sizeof(pop[p])); pE[p]=E;
    if(E<bestE) rec(E);
  }
  long long cyc=0;
  while(el()<tlimit*(1.0-polishFrac)){
    int i1=(int)(rnd()%POP), i2=(int)(rnd()%POP); while(i2==i1) i2=(int)(rnd()%POP);
    int child[N];
    for(int i=0;i<N;i++) child[i]= (rnd()&1)? pop[i1][i] : pop[i2][i];
    if((rnd()%100)<15){ int p=(int)(rnd()%N); child[p]=-child[p]; }
    loadseq(child); descent(stopK);
    long long e=E;
    /* replace worst if better and distinct */
    int w=0; for(int p=1;p<POP;p++) if(pE[p]>pE[w]) w=p;
    if(e<pE[w]){
      int dup=0; for(int p=0;p<POP;p++) if(pE[p]==e && memcmp(pop[p],Ap+N,sizeof(child))==0){dup=1;break;}
      if(!dup){ memcpy(pop[w],Ap+N,sizeof(child)); pE[w]=e; }
    }
    cyc++;
  }
  /* polish best with tabu */
  loadseq(bestseq);
  while(el()<tlimit){ tabuLS(2000,12,seedseq); }
  rec(bestE);
  fprintf(stderr,"done E=%lld score=%lld iters=%lld children=%lld\n",bestE,15842000000LL/bestE,iters,cyc);
  return 0;
}
