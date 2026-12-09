#include <stdio.h>
#include <stdlib.h>
#define N 178
static int a[N],C[N]; static long long E;
static long long computeE(void){long long e=0;for(int k=1;k<N;k++){long long c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=(int)c;e+=c*c;}return e;}
static inline int delta(int i){const int ai=a[i];int d=0;int lim=i<N-1-i?i:N-1-i;int k;
 for(k=1;k<=lim;k++){int s=a[i-k]+a[i+k];d+=4*s*s-4*ai*s*C[k];}
 int hi=i<N-1?i:N-1; for(k=lim+1;k<=hi;k++){int s=a[i-k];d+=4-4*ai*s*C[k];}
 int hi2=N-1-i; for(k=lim+1;k<=hi2;k++){int s=a[i+k];d+=4-4*ai*s*C[k];}
 return d;}
static inline void doflip(int i){int ai=a[i];for(int k=1;k<N;k++){int s=0;if(i-k>=0)s+=a[i-k];if(i+k<N)s+=a[i+k];C[k]-=2*ai*s;}a[i]=-ai;}
int main(){srand(7);for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;E=computeE();
 for(int t=0;t<20000;t++){int i=rand()%N;int d=delta(i);doflip(i);E+=d;
   long long e2=computeE(); if(e2!=E){printf("MISMATCH t=%d i=%d %lld %lld\n",t,i,E,e2);return 1;} E=e2;}
 printf("OK\n");return 0;}
