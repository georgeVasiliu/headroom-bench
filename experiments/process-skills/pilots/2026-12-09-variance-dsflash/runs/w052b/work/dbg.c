#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define N 178
static int a[N],C[N]; static long long E;
static void compute(){ for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c;} E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k]; }
static long long dvec(int i,int*d){ int ai=a[i]; long long dE=0;
 for(int k=1;k<N;k++){ int s=0; if(i+k<N) s+=a[i+k]; if(i-k>=0) s+=a[i-k];
  int dd=-2*ai*s; d[k]=dd; int nc=C[k]+dd; dE+=(long long)nc*nc-(long long)C[k]*C[k]; } return dE; }
static void app(int i,int*d){ for(int k=1;k<N;k++) C[k]+=d[k]; a[i]=-a[i]; }
int main(){ srand(1); for(int i=0;i<N;i++) a[i]=rand()&1?1:-1; compute();
 int d1[N],d2[N]; long long E0=E;
 for(int it=0;it<100000;it++){
  int j=rand()%89, m=N-1-j; long long dE=dvec(j,d1); app(j,d1); long long dE2=dvec(m,d2); app(m,d2); E+=dE+dE2;
  if(E!=E0 && 0){}
  if(it%10000==0){ long long Es=E; compute(); printf("it=%d E=%lld recomputed=%lld\n",it,Es,E); E=Es; }
 }
 return 0; }
