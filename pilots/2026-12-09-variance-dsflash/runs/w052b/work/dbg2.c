#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define N 178
static int a[N],C[N]; static long long E;
static unsigned long long st;
static inline unsigned long long xr(){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline double ur(){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline int rnd(int n){ return (int)(ur()*n); }
static void compute(){ for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c;} E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k]; }
static long long dvec(int i,int*d){ int ai=a[i]; long long dE=0;
 for(int k=1;k<N;k++){ int s=0; if(i+k<N) s+=a[i+k]; if(i-k>=0) s+=a[i-k];
  int dd=-2*ai*s; d[k]=dd; int nc=C[k]+dd; dE+=(long long)nc*nc-(long long)C[k]*C[k]; } return dE; }
static void app(int i,int*d){ for(int k=1;k<N;k++) C[k]+=d[k]; a[i]=-a[i]; }
int main(){ st=1234567; int fv=89;
 for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1; for(int j=0;j<fv;j++) a[N-1-j]=(j&1)?-a[j]:a[j];
 compute(); int d1[N],d2[N]; double T=3.0;
 for(int it=0;it<200000;it++){
  int j=rnd(fv),i1,i2; int m=N-1-j;
  long long dE=dvec(j,d1); app(j,d1); long long dE2=dvec(m,d2);
  int acc = (dE+dE2<=0 || ur()<exp(-(double)(dE+dE2)/T));
  if(acc){ app(m,d2); E+=dE+dE2; } else { app(j,d1); }
  long long Es=E; compute();
  if(Es!=E){ printf("MISMATCH it=%d acc=%d dE=%lld dE2=%lld Es=%lld rec=%lld j=%d\n",it,acc,dE,dE2,Es,E,j); return 0; }
  E=Es;
 }
 printf("ok\n"); return 0; }
