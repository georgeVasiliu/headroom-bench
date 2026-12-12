#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXN 512
static int N; static signed char a[MAXN]; static int C[MAXN]; static long long E;
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static long long recompute(void){ long long e=0; for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; e+=(long long)s*s;} return e; }
static int deltaE(int p){
  int ap=a[p]; int d=0; int kmax=N-1;
  int m = p < kmax-p ? p : kmax-p; int K=kmax-m;
  for(int k=1;k<=m;k++){ int t=a[p+k]+a[p-k]; d += 4*t*(t-ap*C[k]); }
  if(p>m){ for(int k=m+1;k<=K;k++){ int t=a[p-k]; d += 4*t*(t-ap*C[k]); } }
  else { for(int k=m+1;k<=K;k++){ int t=a[p+k]; d += 4*t*(t-ap*C[k]); } }
  return d;
}
static void doflip(int p,int d){
  int ap=a[p]; int kmax=N-1; int m = p < kmax-p ? p : kmax-p; int K=kmax-m;
  for(int k=1;k<=m;k++){ int t=a[p+k]+a[p-k]; C[k] -= 2*ap*t; }
  if(p>m){ for(int k=m+1;k<=K;k++){ int t=a[p-k]; C[k] -= 2*ap*t; } }
  else { for(int k=m+1;k<=K;k++){ int t=a[p+k]; C[k] -= 2*ap*t; } }
  a[p]=-ap; E+=d;
}
int main(int argc,char**argv){
  N=atoi(argv[1]);
  for(int trial=0;trial<50;trial++){
    for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; C[k]=s;}
    E=recompute();
    for(int step=0;step<2000;step++){
      if(E!=recompute()){ printf("E MISMATCH\n"); return 1; }
      int p=(int)(rnd()%N); int d=deltaE(p);
      long long before=E; doflip(p,d);
      long long r=recompute();
      if(E!=r){ printf("BAD p=%d d=%d E=%lld recomputed=%lld before=%lld\n",p,d,E,r,before); return 1; }
      // verify C array
      for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; if(s!=C[k]){printf("C MISMATCH k=%d\n",k);return 1;}}
    }
  }
  printf("ALL OK\n");
  return 0;
}
