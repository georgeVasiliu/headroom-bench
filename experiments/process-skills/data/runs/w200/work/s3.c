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
static void noteBest(){ if(E<bestE){bestE=E; for(int i=1;i<=N;i++) best[i]=A(i);} }
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):5.0;
  rs=argc>2?strtoull(argv[2],0,10):88172645463325252ULL; if(!rs)rs=12345;
  double T0=argc>3?atof(argv[3]):500.0, T1=argc>4?atof(argv[4]):1.0;
  mkLegendre();
  clock_t t0=clock();
  int tmp[N+1]; long le=1L<<60; int lb[N+1];
  for(int rot=0;rot<179;rot++)for(int md=0;md<2;md++){
    memset(ap,0,sizeof(ap));
    for(int i=0;i<N;i++) A(i+1)=LEG[(rot+i+md)%179];
    computeC(); if(E<le){le=E; for(int i=1;i<=N;i++) lb[i]=A(i);} }
  bestE=le; memcpy(best,lb,sizeof(best));
  long att=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>=tl)break;
    memset(ap,0,sizeof(ap)); for(int i=1;i<=N;i++) A(i)=lb[i];
    computeC(); noteBest();
    double T=T0*pow(T1/T0, el/tl);
    for(int it=0;it<2000;it++){
      int j=1+ri(N); att++;
      int d=deltaFlip(j);
      if(d<=0 || r01()<exp(-(double)d/T)) doFlip(j,d);
      noteBest();
    }
  }
  printf("bestE %ld att %ld time %.2f\n",bestE,att,(double)(clock()-t0)/CLOCKS_PER_SEC);
  FILE*f=fopen("best_a.txt","w"); for(int i=1;i<=N;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
