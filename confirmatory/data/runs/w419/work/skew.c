#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>
#define NM 200
static int n; static int16_t a[NM]; static int32_t C[NM]; static int16_t A[3*NM]; static int E;
static unsigned long long rs=12345;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>32); }
static void compute(void){ E=0; for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+= a[i]*a[i+k]; C[k]=c; E+=c*c;} for(int i=0;i<n;i++) A[i+NM]=a[i]; }
static inline void doflip(int j){ int aj=a[j]; for(int k=1;k<n;k++){ int t=A[j+k+NM]+A[j-k+NM]; int d=-2*aj*t; E += d*(2*C[k]+d); C[k]+=d;} a[j]=-aj; A[j+NM]=-aj; }
static inline int deltaE(int j){ int aj=a[j]; int dE=0; for(int k=1;k<n;k++){ int t=A[j+k+NM]+A[j-k+NM]; int d=-2*aj*t; dE += d*(2*C[k]+d);} return dE; }
static int bestE=INT_MAX; static int16_t besta[NM]; static long long iters=0;
static void save(const char*path){ FILE*f=fopen(path,"w"); for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}
int main(int argc,char**argv){
  long long seed=atoll(argv[1]); double tlim=atof(argv[2]); n=atoi(argv[3]);
  int tlo=atoi(argv[4]), thi=atoi(argv[5]);
  rs=seed*2862933555777941757ULL+3037000493ULL; if(!rs)rs=88172645463325252ULL; for(int i=0;i<100;i++)rnd();
  int h=n/2; static int tabu[NM]; 
  clock_t t0=clock();
  for(int i=0;i<h;i++){ a[i]=(rnd()&1)?1:-1; a[n-1-i] = ((i&1)?-1:1)*a[i]; }  /* skew: a_{n+1-i}=(-1)^{i+1} a_i, i 1-based */
  if(n&1) a[h]=(rnd()&1)?1:-1;
  compute();
  int bestE=E; static int16_t besta2[NM]; memcpy(besta2,a,sizeof(a));
  long long iter=0; long long sinceimp=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    iter++; iters++;
    int bi=-1,bd=INT_MAX;
    for(int i=0;i<h;i++){
      int j=n-1-i;
      int d1=deltaE(i); doflip(i); int d2=deltaE(j); doflip(j); doflip(j); doflip(i);
      int dE=d1+d2;
      if(tabu[i]>iter && !(E+dE<bestE)) continue;
      if(dE<bd){bd=dE;bi=i;} else if(dE==bd&&(rnd()&1))bi=i;
    }
    { int i=bi,j=n-1-i; doflip(i); doflip(j); tabu[i]=(int)(iter%1000000000LL)+tlo+(int)(rnd()%(unsigned)(thi-tlo+1)); }
    if(E<bestE){ bestE=E; memcpy(besta2,a,sizeof(a)); }
  }
  fprintf(stderr,"n=%d iters=%lld bestE=%d F=%.3f\n",n,iters,bestE,n*(double)n/(2.0*bestE));
  memcpy(a,besta2,sizeof(a)); compute();
  printf("BEST %d\n",E);
  { /* check odd C zero */ int z=1; for(int k=1;k<n;k+=2) if(C[k]!=0) z=0; printf("odd C all zero: %d\n",z); }
  save("/work/skewbest.txt");
  return 0;
}
