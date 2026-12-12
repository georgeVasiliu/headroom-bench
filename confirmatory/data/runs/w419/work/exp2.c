#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>
#define N 178
static int16_t a[N]; static int32_t C[N]; static int16_t A[3*N]; static int E;
static unsigned long long rs=777;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>32); }
static void compute(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+= a[i]*a[i+k]; C[k]=c; E+=c*c;} for(int i=0;i<N;i++) A[i+N]=a[i]; }
static inline void doflip(int j){ int aj=a[j]; for(int k=1;k<N;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; E += d*(2*C[k]+d); C[k]+=d;} a[j]=-aj; A[j+N]=-aj; }
static inline int deltaE(int j){ int aj=a[j]; int dE=0; for(int k=1;k<N;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; dE += d*(2*C[k]+d);} return dE; }
static int mv1[90],mv2[90],nmov;
static void buildnear(void){ nmov=0; for(int j=0;j<88;j++){mv1[nmov]=j;mv2[nmov]=177-j;nmov++;} mv1[nmov]=88;mv2[nmov]=-1;nmov++; mv1[nmov]=89;mv2[nmov]=-1;nmov++; }
static void initnear(void){ for(int j=0;j<90;j++) a[j]=(rnd()&1)?1:-1; for(int j=0;j<88;j++) a[177-j]=(((j+1)&1)?-1:1)*a[j]; compute(); }
static int moveDelta(int m){ int d=deltaE(mv1[m]); doflip(mv1[m]); if(mv2[m]>=0){ d+=deltaE(mv2[m]); doflip(mv2[m]); doflip(mv2[m]); } doflip(mv1[m]); return d; }
static void applymove(int m){ doflip(mv1[m]); if(mv2[m]>=0) doflip(mv2[m]); }
int main(){
  buildnear();
  long long sum=0; int best=INT_MAX; int n=2000;
  int oddmax=0;
  for(int t=0;t<n;t++){ initnear(); sum+=E; if(E<best)best=E; for(int k=1;k<N;k+=2) if(abs(C[k])>oddmax) oddmax=abs(C[k]); }
  printf("near-skew random: avg=%.0f best=%d maxAbsOddC=%d\n",(double)sum/n,best,oddmax);
  /* descent in near-skew space */
  sum=0;best=INT_MAX;
  for(int t=0;t<300;t++){ initnear(); int imp=1; while(imp){ imp=0; int bm=-1,bd=0;
      for(int m=0;m<nmov;m++){int d=moveDelta(m); if(d<bd){bd=d;bm=m;}}
      if(bm>=0){applymove(bm);imp=1;} } sum+=E; if(E<best)best=E; }
  printf("near-skew descent: avg=%.0f best=%d\n",(double)sum/300,best);
  /* full random energy */
  sum=0;best=INT_MAX;
  for(int t=0;t<2000;t++){ for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1; compute(); sum+=E; if(E<best)best=E; }
  printf("full random: avg=%.0f best=%d\n",(double)sum/2000,best);
  return 0;
}
