#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
static int jacobi(int a,int n){int t=1; a%=n; while(a){while((a&1)==0){a>>=1; if(((n&7)==3)||((n&7)==5))t=-t;} int tmp=a;a=n;n=tmp; if((a&3)==3&&(n&3)==3)t=-t; a%=n;} return n==1?t:0;}
static long long energy(int*a,int n){long long E=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];E+=(long long)c*c;}return E;}
static int bestseq[N]; static long long bestE; static int bestn,beststart,bestzero;
static void testseq(int*base,int n,int zero){
  for(int s=0;s<n;s++){
    int seq[N];
    for(int t=0;t<N;t++){
      int v=base[(s+t)%n];
      if(v==0) v=zero;
      seq[t]=v;
    }
    long long E=energy(seq,N);
    if(E<bestE){bestE=E;bestn=n;beststart=s;bestzero=zero;memcpy(bestseq,seq,sizeof(seq));
      // print progress
      printf("n=%d start=%d zero=%d E=%lld F=%.4f\n",n,s,zero,E,31684.0/(2.0*E));
    }
  }
}
int main(){
 bestE=1000000000000LL;
 for(int n=178;n<=2000;n++){
   int base[2001];
   int nz=0;
   for(int i=1;i<=n;i++){base[i-1]=jacobi(i,n); if(base[i-1]==0)nz++;}
   if(nz==n) continue; // all zero
   testseq(base,n,1);
   testseq(base,n,-1);
 }
 printf("BEST n=%d start=%d zero=%d E=%lld F=%.4f\n",bestn,beststart,bestzero,bestE,31684.0/(2.0*bestE));
 for(int i=0;i<N;i++)putchar(bestseq[i]>0?'+':'-');putchar('\n');
 return 0;
}
