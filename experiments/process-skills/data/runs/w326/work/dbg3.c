#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int x[N+1]; static long long Ax[N+1]; static int Ld[N+1];
static int divs[N+1][24]; static int ndivs[N+1]; static long long Ajj[N+1];
static long long curE;
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static void computeAx(){
  for(int i=1;i<=N;i++) Ax[i]=0;
  static long long P[N+2], Q[N+2];
  for(int d=1; d<=N; d++){ int L=Ld[d]; long long s=0;
    for(int k=1;k<=L;k++){ s+=x[k*d]; P[k]=s; }
    long long q=0; Q[L+1]=0;
    for(int k=L;k>=1;k--){ q += (long long)(L+1-k)*x[k*d]; Q[k]=q; }
    for(int k=1;k<=L;k++) Ax[k*d] += (long long)(L+1-k)*P[k] + Q[k+1];
  }
  long long E=0; for(int i=1;i<=N;i++) E += (long long)x[i]*Ax[i]; curE=E;
}
static long long bruteE(){
  long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; E+=t*t; } }
  return E;
}
static long long deltaFlip(int j){ return -4LL*x[j]*Ax[j] + 4LL*Ajj[j]; }
static void applyFlip(int j){ int c=-2*x[j];
  for(int di=0;di<ndivs[j];di++){ int d=divs[j][di]; int L=Ld[d]; int jd=j/d;
    for(int m=1;m<=L;m++){ int a=L+1-(m>jd?m:jd); Ax[d*m]+=(long long)c*a; } }
  x[j]=-x[j]; }
static void steepest(){
  for(;;){ long long bd=0; int bj=-1;
    for(int j=1;j<=N;j++){ long long dl=deltaFlip(j); if(dl<bd){bd=dl;bj=j;} }
    if(bj<0) break; curE+=bd; applyFlip(bj); }
}
int main(){
  for(int d=1;d<=N;d++) Ld[d]=N/d;
  for(int i=1;i<=N;i++) ndivs[i]=0;
  for(int d=1;d<=N;d++) for(int m=1;m*d<=N;m++) divs[m*d][ndivs[m*d]++]=d;
  for(int j=1;j<=N;j++){ long long a=0; for(int di=0;di<ndivs[j];di++){int d=divs[j][di]; a+=(long long)(Ld[d]+1-j/d);} Ajj[j]=a; }
  for(int i=1;i<=N;i++) x[i]= (i%2)? 1 : -1;
  computeAx(); printf("init curE=%lld brute=%lld\n",curE,bruteE());
  steepest(); printf("after steep curE=%lld brute=%lld\n",curE,bruteE());
  // now perturb like main
  for(int t=0;t<5;t++){
    int k=2+(int)(xr()%8);
    for(int q=0;q<k;q++){ int j=1+(int)(xr()%N); applyFlip(j); }
    printf("after perturb curE=%lld brute=%lld\n",curE,bruteE());
    steepest(); printf("after steep curE=%lld brute=%lld\n",curE,bruteE());
  }
  return 0;
}
