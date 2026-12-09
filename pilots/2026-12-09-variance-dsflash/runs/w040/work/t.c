#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int Ld[N+1], off[N+1];
static int Sarr[6000], Suf[6000];
static signed char x[N+1];
static int divs[N+1][40], ndiv[N+1];
static long long E;
static unsigned long long rs=12345;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void init(void){ int o=0; for(int d=1;d<=N;d++){Ld[d]=N/d;off[d]=o;o+=Ld[d]+2;} for(int p=1;p<=N;p++){ndiv[p]=0;for(int d=1;d<=p;d++) if(p%d==0) divs[p][ndiv[p]++]=d;} }
static long long computeE(void){ long long tot=0; for(int d=1;d<=N;d++){int t=0,b=off[d],L=Ld[d]; for(int i=1;i<=L;i++){t+=x[d*i];Sarr[b+i]=t;tot+=(long long)t*t;} int s=0; for(int i=L;i>=1;i--){s+=Sarr[b+i];Suf[b+i]=s;} } return tot; }
static inline long long flipdelta(int p){ long long delta=0; int xp=x[p]; for(int k=0;k<ndiv[p];k++){int d=divs[p][k],i=p/d,b=off[d],L=Ld[d]; delta += -4LL*xp*Suf[b+i]+4LL*(L-i+1);} return delta; }
static void doflip(int p){ int xp=x[p]; for(int k=0;k<ndiv[p];k++){int d=divs[p][k],i=p/d,b=off[d],L=Ld[d]; int c=-2*xp; for(int m=i;m<=L;m++){Sarr[b+m]+=c;Suf[b+m]+=c*(L-m+1);} int cc=c*(L-i+1); for(int m=1;m<i;m++) Suf[b+m]+=cc;} x[p]=-xp; }
int main(){ init(); for(int i=1;i<=N;i++) x[i]=(i%2)?1:-1; E=computeE(); printf("E0=%lld\n",E);
 for(int it=0;it<20000;it++){ int p=1+(int)(rnd()%N); long long d=flipdelta(p); doflip(p); E+=d; if(it%500==0){ long long r=computeE(); if(r!=E){printf("MISMATCH it=%d p=%d inc=%lld real=%lld\n",it,p,E,r); return 1;} } }
 printf("ok E=%lld\n",E); return 0; }
