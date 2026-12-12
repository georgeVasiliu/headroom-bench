#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXN 26
static int a[MAXN], b[3*MAXN], C[MAXN], dk[MAXN], N, E;
static void sync_b(void){ for(int i=0;i<3*MAXN;i++) b[i]=0; for(int i=0;i<N;i++) b[N+i]=a[i]; }
static void compute(void){ int e=0; for(int k=1;k<N;k++){int c=0,lim=N-k; for(int i=0;i<lim;i++) c+=a[i]*a[i+k]; C[k]=c; e+=c*c;} E=e; }
static inline int delta_store(int j){ int aj=a[j]; const int*p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); dk[k]=-2*t; acc+=t*(C[k]-t);} return -4*acc; }
static inline void applyflip(int j,int d){ a[j]=-a[j]; b[N+j]=a[j]; for(int k=1;k<N;k++) C[k]+=dk[k]; E+=d; }
int main(int argc,char**argv){
  int n0=atoi(argv[1]), n1=atoi(argv[2]);
  for(N=n0;N<=n1;N++){
    for(int i=0;i<N;i++) a[i]=1;
    sync_b(); compute();
    int mn=E; uint64_t tot=1ULL<<N;
    for(uint64_t g=1; g<tot; g++){
      int j=__builtin_ctzll(g);
      int d=delta_store(j); applyflip(j,d);
      if(E<mn) mn=E;
    }
    printf("N=%d  Emin=%d  F=%.3f\n",N,mn,(double)N*N/(2.0*mn)); fflush(stdout);
  }
  return 0;
}
