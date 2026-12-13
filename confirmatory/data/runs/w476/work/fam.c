#include <stdio.h>
#include <stdlib.h>
#define N 178
int a[N+2]; unsigned long long st=99991;
static inline unsigned long long xr(){st^=st<<13;st^=st>>7;st^=st<<17;return st;}
static inline int rndn(int m){return (int)(xr()%(unsigned)m);}
long long energy(){long long E=0;for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];E+=(long long)c*c;}return E;}
int main(){
  for(int fam=0;fam<4;fam++){
    double sum=0,mn=1e18;int cnt=0;
    for(int t=0;t<300;t++){
      for(int i=1;i<=N;i++)a[i]=0;
      for(int i=1;i<=89;i++)a[i]=(rndn(2)?1:-1);
      if(fam==0){ for(int i=1;i<=89;i++) a[179-i] = (i%2? a[i] : -a[i]); }       /* (-1)^{i+1} */
      if(fam==1){ for(int i=1;i<=89;i++) a[179-i] = (i%2? -a[i] : a[i]); }       /* (-1)^i */
      if(fam==2){ for(int i=1;i<=89;i++) a[179-i] = a[i]; }
      if(fam==3){ for(int i=1;i<=N;i++)a[i]=(rndn(2)?1:-1); }
      long long E=energy(); sum+=E; cnt++; if(E<mn)mn=E;
    }
    printf("fam %d mean=%.1f min=%lld\n",fam,sum/cnt,(long long)mn);
  }
  return 0;
}
