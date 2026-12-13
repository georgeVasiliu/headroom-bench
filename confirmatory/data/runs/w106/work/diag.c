#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 178
static int n=N;
static signed char a[N]; static int C[N]; static signed char b[3*N+10];
static inline uint64_t rnd(uint64_t *s){ uint64_t x=*s; x^=x<<13; x^=x>>7; x^=x<<17; *s=x; return x; }
static void recomputeC(){ memset(b,0,sizeof b); for(int i=0;i<n;i++) b[n+i]=a[i];
  for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; C[k]=s; } }
static int energy(){ int E=0; for(int k=1;k<n;k++) E+=C[k]*C[k]; return E; }
int main(int argc,char**argv){
  uint64_t s = argc>1?strtoull(argv[1],0,10):1;
  int desc = argc>2?atoi(argv[2]):200;
  int hist[40]; memset(hist,0,sizeof hist);
  int best=1<<30;
  for(int d=0; d<desc; d++){
    for(int i=0;i<n;i++) a[i]=(rnd(&s)>>40)&1?1:-1;
    recomputeC(); int E=energy();
    for(;;){
      int bd=1<<30,bj=-1;
      for(int j=0;j<n;j++){ int aj=a[j],base=n+j,dd=0;
        for(int k=1;k<n;k++){ int t=b[base+k]+b[base-k]; int nk=C[k]-2*aj*t; dd+=nk*nk-C[k]*C[k]; }
        if(dd<bd){bd=dd;bj=j;} }
      if(bd>=0) break;
      int aj=a[bj],base=n+bj;
      for(int k=1;k<n;k++){ int t=b[base+k]+b[base-k]; C[k]-=2*aj*t; }
      a[bj]=-aj; b[base]=-aj; E+=bd;
    }
    if(E<best)best=E;
    int bin=E/100; if(bin<40)hist[bin]++;
  }
  printf("best local optimum %d\n",best);
  for(int i=0;i<40;i++) if(hist[i]) printf("E in [%d00,%d99]: %d\n",i,i,hist[i]);
  return 0;
}
