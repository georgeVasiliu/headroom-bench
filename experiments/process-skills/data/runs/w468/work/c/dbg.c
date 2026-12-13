#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int N=16,M=8;
static int a[64],C[64]; static int evenk[64],ne;
int main(){
  ne=0; for(int k=2;k<N;k+=2) evenk[ne++]=k;
  srand(7);
  for(int p=0;p<M;p++) a[p]=(rand()&1)?1:-1;
  for(int p=0;p<M;p++){int q=N-1-p; a[q]=(((p+1)&1)?-1:1)*a[p];}
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}
  for(int it=0;it<20;it++){
    int p=rand()%M;
    int j=p,m=N-1-p,aj=a[j],am=a[m],dmj=m-j;
    for(int t=0;t<ne;t++){
      int k=evenk[t]; int sj=0,sm=0;
      if(j-k>=0)sj+=a[j-k]; if(j+k<N)sj+=a[j+k];
      if(m-k>=0)sm+=a[m-k]; if(m+k<N)sm+=a[m+k];
      int d=-2*(aj*sj+am*sm); if(k==dmj)d+=4*aj*am;
      C[k]+=d;
    }
    a[j]=-a[j];a[m]=-a[m];
    for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];
      if(c!=C[k]){printf("MISMATCH k=%d got %d want %d\n",k,C[k],c); return 1;}}
    int skew=1; for(int p2=0;p2<M;p2++){int q=N-1-p2; if(a[q]!=(((p2+1)&1)?-1:1)*a[p2]) skew=0;}
    if(!skew){printf("NOT SKEW at it %d\n",it); return 1;}
  }
  printf("all ok\n"); return 0;
}
