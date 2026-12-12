#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
#define OFF N
static int ap[3*N+8]; static int C[N+2]; static long E;
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int ri(int n){ return (int)(xr()%(unsigned long long)n); }
#define A(i) ap[(i)+OFF]
static void computeC(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=A(i)*A(i+k); C[k]=c; E+=(long)c*c; } }
static inline int deltaFlip(int j){ int s=0; int aj=A(j);
  for(int k=1;k<N;k++){ int d=A(j-k)+A(j+k); int dk=-2*aj*d; s+= 2*C[k]*dk + dk*dk; } return s; }
static inline void doFlip(int j,int dE){ int aj=A(j);
  for(int k=1;k<N;k++){ int d=A(j-k)+A(j+k); C[k]+= -2*aj*d; } A(j)=-aj; E+=dE; }
static int LEG[179];
static void mkLegendre(){ int p=179; LEG[0]=1; for(int x=1;x<p;x++){ long v=1; for(int e=0;e<(p-1)/2;e++) v=(v*x)%p; LEG[x]=(v==1)?1:-1; } }
static int dEa[N+2]; static long tabuUntil[N+2];
static long tabu(long iters,int ten){
  long be=E; for(int i=1;i<=N;i++) tabuUntil[i]=0; long it=0;
  while(it<iters){ int bd=1<<30,bj=-1;
    for(int j=1;j<=N;j++){ int d=deltaFlip(j); dEa[j]=d;
      if(it>=tabuUntil[j]||E+d<be){ if(d<bd){bd=d;bj=j;} } }
    if(bj<0){ for(int j=1;j<=N;j++) if(dEa[j]<bd){bd=dEa[j];bj=j;} }
    doFlip(bj,bd); it++; tabuUntil[bj]=it+ten/2+ri(ten/2+1); if(E<be)be=E; }
  return be;
}
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10):88172645463325252ULL; if(!rs)rs=12345;
  mkLegendre(); clock_t t0=clock();
  int lb[N+1]; long le=1L<<60;
  for(int rot=0;rot<179;rot++)for(int md=0;md<2;md++){ memset(ap,0,sizeof(ap));
    for(int i=0;i<N;i++) A(i+1)=LEG[(rot+i+md)%179]; computeC(); if(E<le){le=E; for(int i=1;i<=N;i++) lb[i]=A(i);} }
  printf("legendre best %ld\n",le);
  int tens[4]={5,10,20,40};
  for(int t=0;t<4;t++){ long bb=1L<<60;
    for(int r=0;r<6;r++){ memset(ap,0,sizeof(ap)); for(int i=1;i<=N;i++) A(i)=(ri(2)?1:-1); computeC(); long e=tabu(30000,tens[t]); if(e<bb)bb=e; }
    printf("tenure %d random 6x30000 -> best %ld\n",tens[t],bb); }
  { memset(ap,0,sizeof(ap)); for(int i=1;i<=N;i++) A(i)=lb[i]; computeC();
    printf("tabu from legendre 600000 -> %ld\n", tabu(600000,14)); }
  printf("time %.2f\n",(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
