#include <stdio.h>
#include <stdlib.h>
#define N 178
static int a[N], C[N], S[N], delta[N];
static long E;
static unsigned long long rs=12345;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static void recompute(void){
  E=0;
  for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];C[k]=s;E+=(long)s*s;}
  for(int j=0;j<N;j++){int m=(j<N-1-j)?j:N-1-j;int s=0;for(int k=1;k<=m;k++)s+=a[j+k]*a[j-k];S[j]=s;}
}
static inline void computeDeltas(void){
  const int base=4*(N-1);
  for(int j=0;j<N;j++){
    int T=0; const int *aj=a+j;
    for(int k=1;k<N-j;k++) T+=C[k]*aj[k];
    for(int k=1;k<=j;k++) T+=C[k]*aj[-k];
    delta[j]=-4*a[j]*T+base+8*S[j];
  }
}
static inline void doFlip(int t){
  int at=a[t];
  for(int k=1;k<N;k++){int s=0;if(t+k<N)s+=a[t+k];if(t-k>=0)s+=a[t-k];int d=-2*at*s;E+=2*(long)C[k]*d+(long)d*d;C[k]+=d;}
  int lo=(t+1)/2,hi=(t+N-1)/2;
  for(int j=lo;j<=hi;j++){if(j==t)continue;int idx=2*j-t;if(idx>=0&&idx<N)S[j]-=2*at*a[idx];}
  a[t]=-at;
}
int main(){
  for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;
  recompute();
  int bad=0;
  for(int it=0;it<20000;it++){
    long E0=E; computeDeltas();
    int t=xr()%N; long pred=E0+delta[t];
    doFlip(t);
    long chk; { long e=0; for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];e+=(long)s*s;} chk=e; }
    if(E!=chk||pred!=E){printf("MISMATCH it=%d E=%ld chk=%ld pred=%ld delta=%d\n",it,E,chk,pred,delta[t]);bad++;if(bad>3)break;}
  }
  printf("done bad=%d\n",bad);
  return 0;
}
