#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#define N 650
static int x[N+1],M[N+1],S[N+1][N+1],T[N+1][N+1],divs[N+1][32],ndiv[N+1];
static long long E;
static uint64_t rs=1;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static inline int rndn(int n){ return (int)(xr()%(uint64_t)n); }
static void build(void){ for(int d=1;d<=N;d++)M[d]=N/d; for(int d=1;d<=N;d++)for(int i=d;i<=N;i+=d)divs[i][ndiv[i]++]=d;}
static void compute_all(void){ E=0; for(int d=1;d<=N;d++){int s=0; for(int m=1;m<=M[d];m++){s+=x[m*d];S[d][m]=s;} int t=0; for(int m=M[d];m>=1;m--){t+=S[d][m];T[d][m]=t;} for(int m=1;m<=M[d];m++)E+=(long long)S[d][m]*S[d][m];}}
static long long delta(int k){ long long dl=0;int xk=x[k]; for(int i=0;i<ndiv[k];i++){int d=divs[k][i],t=k/d; dl+=-4LL*xk*T[d][t]+4LL*(M[d]-t+1);} return dl;}
static void doflip(int k){ int xk=x[k]; for(int i=0;i<ndiv[k];i++){int d=divs[k][i],t=k/d; for(int m=t;m<=M[d];m++){S[d][m]-=2*xk;T[d][m]-=2*xk*(M[d]-m+1);}} x[k]=-xk;}
int main(){ build(); for(int i=1;i<=N;i++)x[i]=(xr()&1)?1:-1; compute_all();
 long long Einc=E; long long Et;
 for(int s=0;s<60;s++){
   double TT=4.0*pow(0.02/4.0,(double)s/59);
   for(int it=0;it<N;it++){
     int k=1+rndn(N); long long dl=delta(k);
     int acc = (dl<=0||urand()<exp(-(double)dl/TT));
     if(acc){ doflip(k); Einc+=dl; }
     if(acc){ long long sv=Einc; compute_all(); if(sv!=E){ printf("MISMATCH s=%d it=%d k=%d dl=%lld inc=%lld true=%lld\n",s,it,k,dl,sv,E); return 1;} Einc=sv; }
   }
   Et=E; compute_all();
   if(Einc!=E){ printf("MISMATCH sweep %d inc=%lld true=%lld\n",s,Einc,E); return 1;}
   E=Einc;
 }
 printf("all ok E=%lld\n",Einc); return 0;}
