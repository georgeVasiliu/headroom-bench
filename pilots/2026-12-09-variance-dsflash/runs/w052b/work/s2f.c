#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
static int a[N], C[N];
static long long E;
static unsigned long long st;
static inline unsigned long long xr(){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline double ur(){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline int rnd(int n){ return (int)(ur()*n); }
static void compute(){ for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c;} E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k]; }
static long long dvec(int i,int*d){ int ai=a[i]; long long dE=0;
 for(int k=1;k<N;k++){ int s=0; if(i+k<N) s+=a[i+k]; if(i-k>=0) s+=a[i-k];
  int dd=-2*ai*s; d[k]=dd; int nc=C[k]+dd; dE+=(long long)nc*nc-(long long)C[k]*C[k]; } return dE; }
static void app(int i,int*d){ for(int k=1;k<N;k++) C[k]+=d[k]; a[i]=-a[i]; }
int main(){ st=999983; int fv=89;
 for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1; for(int j=0;j<fv;j++) a[N-1-j]=(j&1)?-a[j]:a[j];
 compute(); int d1[N],d2[N]; double T=3.0, decay=pow(0.3/3.0,1.0/2e6);
 for(long long it=0;it<2000000;it++){
  int j=rnd(fv), m=N-1-j;
  long long dE=dvec(j,d1); app(j,d1); long long dE2=dvec(m,d2);
  long long tot=dE+dE2;
  int acc=(tot<=0 || ur()<exp(-(double)tot/T));
  if(acc){ app(m,d2); E+=tot; } else { app(j,d1); }
  T*=decay;
  long long s=0; for(int k=1;k<N;k++) s+=(long long)C[k]*C[k];
  if(s!=E){ printf("E-DRIFT it=%lld acc=%d E=%lld sumC2=%lld\n",it,acc,E,s); return 0; }
  for(int q=0;q<fv;q++){ if(a[N-1-q]!=(((q&1)?-1:1)*a[q])){ printf("SKEW-DRIFT it=%lld q=%d\n",it,q); return 0; } }
  if(it%1000==0){ long long Es=E; compute(); if(Es!=E){ printf("FULL-DRIFT it=%lld acc=%d Es=%lld rec=%lld\n",it,acc,Es,E); return 0;} E=Es; }
 }
 printf("ok\n"); return 0; }
