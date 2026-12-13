#include <stdio.h>
#include <stdlib.h>
#define N 178
static int a[N+2],C[N+2];
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void computeC(void){ for(int k=1;k<N;k++){ int s=0; for(int i=1;i<=N-k;i++) s+=a[i]*a[i+k]; C[k]=s; } }
static long long deltaE(int j){ int aj=a[j]; long long t=0;
  for(int k=1;k<N;k++){ int s=0; int p=j-k; if(p>=1)s+=a[p]; p=j+k; if(p<=N)s+=a[p]; if(s) t+=(long long)C[k]*s; }
  int m=(j-1<N-j)?(j-1):(N-j); return -4LL*aj*t+4LL*(3*m+N-1); }
static void applyFlip(int j){ int aj=a[j];
  for(int k=1;k<N;k++){ int s=0; int p=j-k; if(p>=1)s+=a[p]; p=j+k; if(p<=N)s+=a[p]; C[k]+=-2*aj*s; } a[j]=-aj; }
int main(){ srand(7); for(int i=1;i<=N;i++) a[i]=(rand()&1)?1:-1; computeC();
  long long E=energy(); printf("E0=%lld\n",E);
  for(int step=0;step<200000;step++){
    long long bd=1LL<<62; int bj=0;
    for(int j=1;j<=N;j++){ long long d=deltaE(j); if(d<bd){bd=d;bj=j;} }
    if(bd>=0) { printf("local min at step %d E=%lld bd=%lld\n",step,E,bd); break; }
    applyFlip(bj); E+=bd;
    if(E!=energy()){ printf("MISMATCH step %d E=%lld real=%lld\n",step,E,energy()); return 1; }
  }
  printf("E=%lld\n",E);
  return 0; }
