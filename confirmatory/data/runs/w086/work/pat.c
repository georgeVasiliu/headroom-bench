#include <stdio.h>
#include <stdlib.h>
#include <limits.h>
static int N,M; static int a[64]; static long long bp[1<<12];
static long long energy(void){long long E=0;for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];E+=(long long)c*c;}return E;}
int main(int argc,char**argv){N=atoi(argv[1]);M=N/2;int NP=1<<M;
 for(int i=0;i<NP;i++)bp[i]=LLONG_MAX;
 for(long long m=0;m<(1LL<<N);m++){ for(int i=1;i<=N;i++)a[i]=(m>>(i-1)&1)?1:-1;
   long long e=energy(); int pat=0;
   for(int i=1;i<=M;i++) if(a[i]*a[N+1-i]<0) pat|=1<<(i-1);
   if(e<bp[pat])bp[pat]=e;
 }
 // print the best patterns
 for(int r=0;r<6;r++){ long long be=LLONG_MAX;int bi=-1;
   for(int i=0;i<NP;i++) if(bp[i]<be){be=bp[i];bi=i;}
   printf("pattern "); for(int i=0;i<M;i++) putchar((bi>>i&1)?'-':'+'); printf(" bestE=%lld MF=%.2f\n",be,(double)N*N/(2*be));
   bp[bi]=LLONG_MAX;
 }
 return 0;}
