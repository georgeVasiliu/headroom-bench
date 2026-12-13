#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
static int a[N+1]; static int C[N+1]; static long E;
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int ri(int n){ return (int)(xr()%(unsigned long long)n); }
static void computeC(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long)c*c; } }
static inline long deltaFlip(int j){
  long s=0; int aj=a[j]; int m=(j-1<N-j)?(j-1):(N-j); int k;
  for(k=1;k<=m;k++){ int d=a[j-k]+a[j+k]; int dk=-2*aj*d; s+= 2L*C[k]*dk + (long)dk*dk; }
  for(k=m+1;k<=j-1;k++){ int d=a[j-k]; int dk=-2*aj*d; s+= 2L*C[k]*dk + (long)dk*dk; }
  for(k=m+1;k<=N-j;k++){ int d=a[j+k]; int dk=-2*aj*d; s+= 2L*C[k]*dk + (long)dk*dk; }
  return s;
}
static inline void doFlip(int j,long dE){
  int aj=a[j]; int m=(j-1<N-j)?(j-1):(N-j); int k;
  for(k=1;k<=m;k++){ int d=a[j-k]+a[j+k]; C[k]+= -2*aj*d; }
  for(k=m+1;k<=j-1;k++){ int d=a[j-k]; C[k]+= -2*aj*d; }
  for(k=m+1;k<=N-j;k++){ int d=a[j+k]; C[k]+= -2*aj*d; }
  a[j]=-aj; E+=dE;
}
static int LEG[179];
static void mkLegendre(){ int p=179; LEG[0]=1; for(int x=1;x<p;x++){ long v=1; for(int e=0;e<(p-1)/2;e++) v=(v*x)%p; LEG[x]=(v==1)?1:-1; } }
static long bestE=1L<<60; static int best[N+1];
static long dEarr[N+1]; static long tabuUntil[N+1];
static void noteBest(){ if(E<bestE){bestE=E;memcpy(best,a,sizeof(a));} }
static void tabuRun(long iters, clock_t t0, double tl){
  for(int i=1;i<=N;i++) tabuUntil[i]=0;
  long it=0;
  while(it<iters){
    if((it&255)==0){ double e2=(double)(clock()-t0)/CLOCKS_PER_SEC; if(e2>=tl) return; }
    long bd=1L<<60; int bj=-1;
    for(int j=1;j<=N;j++){ long d=deltaFlip(j); dEarr[j]=d;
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
  int initmode=argc>3?atoi(argv[3]):1;
  long iters=argc>4?atol(argv[4]):4000;
  mkLegendre();
  clock_t t0=clock();
  long runs=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>=tl)break;
    if(initmode==1){ int rot=ri(179),md=ri(2); for(int i=0;i<N;i++) a[i+1]=LEG[(rot+i+md)%179]; int np=ri(4); for(int t=0;t<np;t++) a[1+ri(N)]*=-1; }
    else if(initmode==2){ // start from global best with perturbation
      if(bestE>=(1L<<59)){ for(int i=1;i<=N;i++) a[i]=(ri(2)?1:-1); }
      else { memcpy(a,best,sizeof(a)); int np=3+ri(10); for(int t=0;t<np;t++) a[1+ri(N)]*=-1; }
    }
    else { for(int i=1;i<=N;i++) a[i]=(ri(2)?1:-1); }
    computeC(); noteBest();
    tabuRun(iters,t0,tl);
    runs++;
  }
  printf("bestE %ld runs %ld time %.2f\n",bestE,runs,(double)(clock()-t0)/CLOCKS_PER_SEC);
  FILE*f=fopen("best_a.txt","w"); for(int i=1;i<=N;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
