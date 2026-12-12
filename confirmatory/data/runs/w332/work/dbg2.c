#include <stdio.h>
#include <stdlib.h>
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int main(){int N=650; rs=7*2654435761ULL+88172645463325252ULL; int K0=16;
 for(int i=0;i<200000;i++){ int K=K0,got=0; int d=1+(int)(rnd()%N); int n=N/d;
   if(n>=2){int span=K; if(span>n)span=n; int j0=(int)(rnd()%(n-span+1));
     int S[64]; for(int t=0;t<span;t++){S[t]=(j0+t)*d-1; if(S[t]<0||S[t]>=N){printf("BAD d=%d n=%d span=%d j0=%d t=%d S=%d\n",d,n,span,j0,t,S[t]);return 1;}}
     got=1; K=span;}
 }
 printf("ok\n"); return 0;}
