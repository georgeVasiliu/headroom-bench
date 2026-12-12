#include <stdio.h>
#include <stdlib.h>
#define N 30
int a[N],C[N],T[N],D[N];
static unsigned long long rs=12345;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
long long Ediff(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
int main(){
  for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;
  int C0[N],T0[N];
  // init maintained structures
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}
  for(int j=0;j<N;j++){int t=0;int lim=j<N-1-j?j:N-1-j;for(int k=1;k<=lim;k++)t+=a[j-k]*a[j+k];T[j]=t;}
  long long E=Ediff();
  int badC=0,badT=0,badD=0;
  for(int it=0;it<3000;it++){
    // compute D
    for(int j=0;j<N;j++){
      int s=0;for(int i=0;i<j;i++)s+=C[j-i]*a[i];for(int i=j+1;i<N;i++)s+=C[i-j]*a[i];
      D[j]=-4*a[j]*s+4*(N-1)+8*T[j];
    }
    int p=(int)(xr()%N);
    // verify D[p] vs actual
    int save[N];for(int i=0;i<N;i++)save[i]=a[i];
    a[p]=-a[p]; long long E2=Ediff(); a[p]=-a[p];
    if(D[p]!=E2-E) badD++;
    // apply
    int ap=a[p];
    for(int k=1;k<N;k++){int s=0,i;i=p-k;if(i>=0)s+=a[i];i=p+k;if(i<N)s+=a[i];if(s)C[k]+=-2*ap*s;}
    a[p]=-ap;
    int lo=(p-(N-1)+1)/2;if(lo<0)lo=0;int hi=(p+N-1)/2;if(hi>N-1)hi=N-1;
    for(int j=lo;j<=hi;j++){if(j==p)continue;int id=2*j-p;if(id<0||id>=N)continue;T[j]+=-2*ap*a[id];}
    E=E2;
    // verify maintained C,T
    for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];if(c!=C[k])badC++;}
    for(int j=0;j<N;j++){int t=0;int lim=j<N-1-j?j:N-1-j;for(int k=1;k<=lim;k++)t+=a[j-k]*a[j+k];if(t!=T[j])badT++;}
  }
  printf("badC=%d badT=%d badD=%d\n",badC,badT,badD);
  return 0;
}
