#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>
#include <math.h>
#define N 178
static int16_t a[N]; static int32_t C[N]; static int16_t A[3*N]; static int E;
static unsigned long long rs=999;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>32); }
static inline double rndd(void){ return (rnd()>>8)*(1.0/16777216.0); }
static void compute(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+= a[i]*a[i+k]; C[k]=c; E+=c*c;} for(int i=0;i<N;i++) A[i+N]=a[i]; }
static inline void doflip(int j){ int aj=a[j]; for(int k=1;k<N;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; E += d*(2*C[k]+d); C[k]+=d;} a[j]=-aj; A[j+N]=-aj; }
static inline int deltaE(int j){ int aj=a[j]; int dE=0; for(int k=1;k<N;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; dE += d*(2*C[k]+d);} return dE; }
int main(int argc,char**argv){
  int mode=atoi(argv[1]); double tlim=atof(argv[2]);
  clock_t t0=clock();
  if(mode==0){ /* steepest descent from random, report distribution */
    int best=INT_MAX,sum=0,cnt=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
      for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1; compute();
      int improved=1;
      while(improved){ improved=0; int bj=-1,bd=0;
        for(int j=0;j<N;j++){int d=deltaE(j); if(d<bd){bd=d;bj=j;}}
        if(bj>=0){doflip(bj);improved=1;} }
      sum+=E;cnt++; if(E<best)best=E;
    }
    printf("descent: runs=%d avg=%.1f best=%d\n",cnt,(double)sum/cnt,best);
  } else { /* SA */
    for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1; compute();
    int best=E; long long moves=0;
    double T=4.0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
      for(int blk=0;blk<2000;blk++){
        int j=rnd()%N; int d=deltaE(j); moves++;
        if(d<=0 || rndd()<exp(-d/T)){ doflip(j); if(E<best)best=E; }
      }
      T*=0.999;
      if(T<0.05){ T=4.0; }
    }
    printf("SA: moves=%lld best=%d\n",moves,best);
  }
  return 0;
}
