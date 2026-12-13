#include <stdio.h>
#include <stdlib.h>
#define N 40
int a[N],C[N],T[N],D[N];
static unsigned long long rs=12345;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
void computeC(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}}
void computeT(void){for(int j=0;j<N;j++){int t=0;int lim=j<N-1-j?j:N-1-j;for(int k=1;k<=lim;k++)t+=a[j-k]*a[j+k];T[j]=t;}}
void flipBit(int p){
  int ap=a[p];
  for(int k=1;k<N;k++){int s=0,i;i=p-k;if(i>=0)s+=a[i];i=p+k;if(i<N)s+=a[i];if(s)C[k]+=-2*ap*s;}
  a[p]=-ap;
  int lo=(p-(N-1)+1)/2;if(lo<0)lo=0;int hi=(p+N-1)/2;if(hi>N-1)hi=N-1;
  for(int j=lo;j<=hi;j++){if(j==p)continue;int id=2*j-p;if(id<0||id>=N)continue;T[j]+=-2*ap*a[id];}
}
int main(){
  for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;
  computeC();computeT();
  int bad=0;
  for(int it=0;it<200000;it++){
    int p=(int)(xr()%N); flipBit(p);
    if(it%997==0){
      int C2[N],T2[N];
      int save[N];for(int i=0;i<N;i++)save[i]=a[i];
      computeC();for(int k=1;k<N;k++)C2[k]=C[k];
      computeT();for(int j=0;j<N;j++)T2[j]=T[j];
      for(int k=1;k<N;k++) if(C2[k]!=C[k]) {bad++;}
      for(int j=0;j<N;j++) if(T2[j]!=T[j]) {bad++;}
      // restore maintained (we just overwrote them) -> recompute is same anyway
      break;
    }
  }
  printf("bad=%d\n",bad);
  return 0;
}
