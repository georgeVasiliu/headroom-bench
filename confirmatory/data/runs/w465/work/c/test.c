#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#define N 178
static int a[N+1],p[3*N+4],C[N]; static long long E;
static unsigned rs=1; static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}for(int i=1;i<=N;i++)p[N+i]=a[i];}
static inline int deltaE(int i){const int*pp=p+N+i;int ai=a[i],s=0;for(int k=1;k<N;k++){int t=pp[k]+pp[-k];int dc=-2*ai*t;s+=2*C[k]*dc+dc*dc;}return s;}
static void do_flip(int i){int ai=a[i];const int*pp=p+N+i;for(int k=1;k<N;k++){int t=pp[k]+pp[-k];int dc=-2*ai*t;E+=2*(long long)C[k]*dc+(long long)dc*dc;C[k]+=dc;}a[i]=-ai;p[N+i]=-ai;}
int main(){
 for(int i=1;i<=N;i++)a[i]=(rnd()&1)?1:-1;
 recompute();
 long long E0=E; int Cs[N]; for(int k=1;k<N;k++)Cs[k]=C[k];
 for(int t=0;t<2000;t++){int i=1+(int)(rnd()%N); long long pred=E+deltaE(i); do_flip(i); recompute(); if(pred!=E){printf("MISMATCH at %d pred=%lld act=%lld\n",t,pred,E);return 1;}}
 printf("OK E=%lld\n",E);
 return 0;}
