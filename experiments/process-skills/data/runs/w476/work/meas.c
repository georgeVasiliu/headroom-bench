#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define NN 178
int n=NN; signed char a[NN+2]; int C[NN+2]; long long E;
unsigned long long st=88172645463325252ULL;
static inline unsigned long long xr(){st^=st<<13;st^=st>>7;st^=st<<17;return st;}
static inline int rndn(int m){return (int)(xr()%(unsigned)m);}
int main(){
  for(int t=0;t<20;t++){
    for(int i=1;i<=n;i++)a[i]=(rndn(2)?1:-1);
    E=0; for(int k=1;k<n;k++){int c=0;for(int i=1;i+k<=n;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}
    double sum=0,sq=0;int cnt=0;int mx=0;
    for(int p=1;p<=n;p++){
      long long de=0;int lo=p-1,hi=n-p;int ap=a[p];
      for(int k=1;k<n;k++){int d=0;if(k<=lo)d+=a[p-k];if(k<=hi)d+=a[p+k];d*=ap;if(d)de+=-4LL*C[k]*d+4LL*d*d;}
      sum+=fabs((double)de);sq+=(double)de*de;cnt++;if(abs((int)de)>mx)mx=abs((int)de);
    }
    printf("E=%lld meanabs=%.1f rms=%.1f max=%d\n",E,sum/cnt,sqrt(sq/cnt),mx);
  }
  return 0;
}
