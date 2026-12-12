#include <stdio.h>
#include <stdlib.h>
#include <string.h>
// exact min over +-1 of length n of sum_d sum_m S^2, via Gray code enumeration
static int n, C[30][30];
static int x[30]; static long long h[30];
long long E;
void build(){
  memset(C,0,sizeof(C));
  for(int d=1;d<=n;d++){ int M=n/d;
    for(int k=1;k<=M;k++) for(int l=1;l<=M;l++){ int w=M+1-(k>l?k:l); C[k*d][l*d]+=w; } }
}
void recompute_h(){ for(int i=1;i<=n;i++){ long long s=0; for(int j=1;j<=n;j++) if(j!=i) s+=(long long)C[i][j]*x[j]; h[i]=s; } }
int main(){
  for(n=1;n<=24;n++){
    build();
    for(int i=1;i<=n;i++) x[i]=1;
    recompute_h();
    long long cur=0; for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) cur+=(long long)C[i][j]*x[i]*x[j];
    long long bd=cur; int bestpat=0;
    long long tot=1LL<<n;
    for(long long g=1; g<tot; g++){
      int b=__builtin_ctzll(g)+1; // bit flipped
      long long delta=-4LL*x[b]*h[b];
      cur+=delta; x[b]=-x[b];
      for(int j=1;j<=n;j++) if(j!=b) h[j]+= -2LL*(-x[b])*C[j][b];
      // careful: old = -x[b] now
      if(cur<bd){ bd=cur; bestpat=g; }
    }
    // decode bestpat
    for(int i=1;i<=n;i++) x[i]=1;
    for(int b=1;b<=n;b++) if((bestpat>>(b-1))&1) x[b]=-x[b];
    printf("n=%2d f=%lld ratio=%.3f  x=", n, bd, (double)bd/n);
    for(int i=1;i<=n;i++) putchar(x[i]>0?'+':'-');
    printf("\n"); fflush(stdout);
  }
  return 0;
}
