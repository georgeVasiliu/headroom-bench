#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#define N 178
#define P 179
static int a[N], C[N], best[N]; static long long E, bestE=LLONG_MAX;
static unsigned long long rs=1234567;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int db[N];
static void computeE(void){ E=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;} }
static inline long long delta_single(int p){ int ap=a[p]; long long de=0;
  for(int k=1;k<N;k++){ int s=0; if(p+k<N)s+=a[p+k]; if(p-k>=0)s+=a[p-k]; int d=-2*ap*s; db[k]=d; de+=2LL*C[k]*d+(long long)d*d; } return de; }
static inline void flip(int p){ long long de=delta_single(p); for(int k=1;k<N;k++)C[k]+=db[k]; a[p]=-a[p]; E+=de; }
static void descend(void){ int imp=1; while(imp){ imp=0; long long bd=0; int bj=-1;
  for(int j=0;j<N;j++){ long long de=delta_single(j); if(de<bd){bd=de;bj=j;} }
  if(bj>=0){ flip(bj); imp=1; } } }
static int legendre(int x){ if(x%P==0) return 0; long long r=1; int e=(P-1)/2,b=x%P;
  for(int t=0;t<e;t++) r=(r*b)%P; return r==1?1:-1; }
int main(int argc,char**argv){
  int chi[P]; for(int i=0;i<P;i++) chi[i]=legendre(i);
  double tlim = argc>2? atof(argv[2]):2.0;
  double st=(double)clock()/CLOCKS_PER_SEC;
  for(int c0=0;c0<2;c0++) for(int r=0;r<P;r++){
    if((double)clock()/CLOCKS_PER_SEC-st>tlim) goto done;
    for(int i=0;i<N;i++){ int v=chi[(i+r)%P]; a[i]= v==0? (c0?-1:1): v; }
    computeE(); descend();
    if(E<bestE){ bestE=E; memcpy(best,a,sizeof a); fprintf(stderr,"E=%lld\n",E); }
  }
  /* extra random restarts */
  while((double)clock()/CLOCKS_PER_SEC-st<tlim){
    for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
    computeE(); descend();
    if(E<bestE){ bestE=E; memcpy(best,a,sizeof a); fprintf(stderr,"rand E=%lld\n",E); }
  }
done:
  FILE*f=fopen(argv[1],"w"); for(int i=0;i<N;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  fprintf(stderr,"BEST E=%lld\n",bestE);
  return 0;
}
