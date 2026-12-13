#include <stdio.h>
#include <stdlib.h>
#include <limits.h>
static int N; static int a[64];
static long long energy(void){long long E=0;for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];E+=(long long)c*c;}return E;}
int main(int argc,char**argv){N=atoi(argv[1]);int M=N/2;
 long long bestAll=LLONG_MAX,bestSkew=LLONG_MAX;int bs[64];
 for(long long m=0;m<(1LL<<N);m++){ for(int i=1;i<=N;i++)a[i]=(m>>(i-1)&1)?1:-1; long long e=energy(); if(e<bestAll)bestAll=e; }
 for(long long m=0;m<(1LL<<M);m++){
   for(int i=1;i<=M;i++){int b=(m>>(i-1)&1)?1:-1;a[i]=b;a[N+1-i]=((i&1)?b:-b);}
   long long e=energy(); if(e<bestSkew){bestSkew=e;for(int i=1;i<=N;i++)bs[i]=a[i];}
 }
 printf("N=%d bestAll=%lld (MF %.2f) bestSkew=%lld (MF %.2f)\n",N,bestAll,(double)N*N/(2*bestAll),bestSkew,(double)N*N/(2*bestSkew));
 printf("skew seq: "); for(int i=1;i<=N;i++)putchar(bs[i]>0?'+':'-'); printf("\n");
 return 0;}
