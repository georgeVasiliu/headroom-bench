#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 178
static signed char a[N]; static int c[N];
static uint32_t rs=1;
static inline uint32_t rnd(void){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs; }
static void compute_c(void){for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];c[k]=s;}}
static inline int delta_flip(int i){
  int lo=i<N-1-i?i:N-1-i, hi=i<N-1-i?N-1-i:i; int S1=0,S2=0;
  for(int k=1;k<=lo;k++){int s=a[i+k]+a[i-k];S1+=c[k]*s;S2+=s*s;}
  for(int k=lo+1;k<=hi;k++){int s=(i+k<N)?a[i+k]:a[i-k];S1+=c[k]*s;S2+=s*s;}
  return -4*(int)a[i]*S1+4*S2;
}
static inline void apply_flip(int i){
  int lo=i<N-1-i?i:N-1-i, hi=i<N-1-i?N-1-i:i; int ai=a[i];
  for(int k=1;k<=lo;k++) c[k]+= -2*ai*(a[i+k]+a[i-k]);
  for(int k=lo+1;k<=hi;k++) c[k]+= -2*ai*((i+k<N)?a[i+k]:a[i-k]);
  a[i]=-ai;
}
int main(int argc,char**argv){
  int trials=argc>1?atoi(argv[1]):100;
  long long sum=0, best=1LL<<60; int hist[40]={0};
  for(int t=0;t<trials;t++){
    for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    compute_c(); long long E=0; for(int k=1;k<N;k++) E+=(long long)c[k]*c[k];
    for(;;){ int bd=0,bi=-1; for(int i=0;i<N;i++){int d=delta_flip(i); if(d<bd){bd=d;bi=i;}}
      if(bi<0)break; apply_flip(bi); E+=bd; }
    sum+=E; if(E<best)best=E; hist[E/250]++;
  }
  printf("avg local min = %lld, best=%lld\n", sum/trials, best);
  for(int b=0;b<40;b++) if(hist[b]) printf("  [%d-%d): %d\n", b*250, b*250+249, hist[b]);
  return 0;
}
