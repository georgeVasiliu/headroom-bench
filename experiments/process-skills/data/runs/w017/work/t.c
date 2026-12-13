#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#define N 178
#define NK (N-1)
#define OFF 200
static int C[NK];
static signed char b[1024];
static long E;
static unsigned long long rs=12345;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }
static void recompute(void){
  for(int k=1;k<N;k++){ int s=0; const signed char*p=b+OFF; for(int i=0;i+k<N;i++) s+=(int)p[i]*p[i+k]; C[k-1]=s; }
  E=0; for(int k=0;k<NK;k++) E+=(long)C[k]*C[k];
}
static inline long dEj(int j){
  const signed char *hi=b+OFF+j, *lo=b+OFF+j; long T=0; int Q=0;
  for(int k=1;k<N;k++){ int s=hi[k]+lo[-k]; T+=(long)C[k-1]*s; Q+=s*s; }
  return -4L*b[OFF+j]*T+4L*Q;
}
static inline void flip(int j){
  int aj=b[OFF+j]; const signed char *hi=b+OFF+j, *lo=b+OFF+j;
  for(int k=1;k<N;k++){ int s=hi[k]+lo[-k]; if(s){ int d=-2*aj*s; int c=C[k-1]+d; E+=(long)c*c-(long)C[k-1]*C[k-1]; C[k-1]=c; } }
  b[OFF+j]=-aj;
}
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
int main(void){
  memset(b,0,sizeof b);
  for(int i=0;i<N;i++) b[OFF+i]=(rnd()&1)?1:-1;
  recompute();
  /* verify deltas */
  for(int t=0;t<200;t++){
    int j=rndint(N); long d=dEj(j); long E0=E; flip(j);
    long E1=E; recompute();
    if(E1!=E){printf("FLIP MISMATCH %ld %ld\n",E,E1);return 1;}
    if(E1-E0!=d){printf("DELTA MISMATCH j=%d d=%ld actual=%ld\n",j,d,E1-E0);return 1;}
    if(rnd()&1) flip(j); recompute();
  }
  printf("delta ok\n");
  /* steepest descent from random starts */
  double t0=now(); int trials=0; long best=1L<<60; long sum=0;
  while(now()-t0<3.0){
    for(int i=0;i<N;i++) b[OFF+i]=(rnd()&1)?1:-1;
    recompute(); trials++;
    while(1){ long bd=0; int bj=-1;
      for(int j=0;j<N;j++){ long d=dEj(j); if(d<bd){bd=d;bj=j;} }
      if(bj<0) break; flip(bj); }
    if(E<best) best=E; sum+=E;
  }
  printf("steepest: trials=%d best=%ld avg=%.1f time=%.2f\n",trials,best,(double)sum/trials,now()-t0);
  return 0;
}
