#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>

#define MAXN 200
#define OFF 256
static int n = 178;
static int8_t A[3*OFF];
static int C[MAXN];
static int E;
static int bestE = INT_MAX;
static int besta[MAXN+2];
static uint64_t rs;
static const char *outfile = "best.txt";

static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)((rnd()>>11)%(uint64_t)m); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void recompute(void){
  E=0;
  for(int k=1;k<n;k++){ int c=0; for(int i=1;i+k<=n;i++) c+=A[OFF+i]*A[OFF+i+k]; C[k]=c; E+=c*c; }
}
static void savebest(void){
  FILE*f=fopen(outfile,"w"); if(!f) return;
  for(int i=1;i<=n;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static inline int delta1(int j){
  int eps=-2*A[OFF+j];
  int delta=0;
  for(int k=1;k<n;k++){
    int d=(A[OFF+j-k]+A[OFF+j+k])*eps;
    delta += 2*C[k]*d + d*d;
  }
  return delta;
}
static inline void apply1(int j){
  int eps=-2*A[OFF+j];
  int delta=0;
  for(int k=1;k<n;k++){
    int d=(A[OFF+j-k]+A[OFF+j+k])*eps;
    delta += 2*C[k]*d + d*d;
    C[k]+=d;
  }
  A[OFF+j]=(int8_t)(-A[OFF+j]);
  E+=delta;
}
static inline int delta2(int p,int q){
  int ep=-2*A[OFF+p], eq=-2*A[OFF+q];
  int k0=q-p; if(k0<0) k0=-k0;
  int cross=ep*eq;
  int delta=0;
  for(int k=1;k<n;k++){
    int d=ep*(A[OFF+p-k]+A[OFF+p+k]) + eq*(A[OFF+q-k]+A[OFF+q+k]);
    if(k==k0) d+=cross;
    delta += 2*C[k]*d + d*d;
  }
  return delta;
}
static inline void apply2(int p,int q){
  int ep=-2*A[OFF+p], eq=-2*A[OFF+q];
  int k0=q-p; if(k0<0) k0=-k0;
  int cross=ep*eq;
  int delta=0;
  for(int k=1;k<n;k++){
    int d=ep*(A[OFF+p-k]+A[OFF+p+k]) + eq*(A[OFF+q-k]+A[OFF+q+k]);
    if(k==k0) d+=cross;
    delta += 2*C[k]*d + d*d;
    C[k]+=d;
  }
  A[OFF+p]=(int8_t)(-A[OFF+p]);
  A[OFF+q]=(int8_t)(-A[OFF+q]);
  E+=delta;
}

/* mode 0: free bits 1..n ; mode 1: skew-symmetric, free bits 1..n/2 */
static int mode=0, nfree=178;
static void buildFromFree(const int8_t*f){
  for(int i=0;i<3*OFF;i++) A[i]=0;
  for(int i=1;i<=nfree;i++) A[OFF+i]=f[i-1];
  if(mode==1){
    int m=n/2;
    for(int i=1;i<=m;i++) A[OFF+n+1-i]=(int8_t)(((i+1)&1)?A[OFF+i]:-A[OFF+i]);
  }
  recompute();
}
static void randomInit(void){
  int8_t f[MAXN];
  for(int i=0;i<nfree;i++) f[i]=(int8_t)((rnd()&1)?1:-1);
  buildFromFree(f);
}

int main(int argc,char**argv){
  mode = (argc>1)?atoi(argv[1]):0;
  rs = (argc>2)?strtoull(argv[2],0,10):12345;
  double tlimit = (argc>3)?atof(argv[3]):10.0;
  int tenBase = (argc>4)?atoi(argv[4]):20;
  int tenRange = (argc>5)?atoi(argv[5]):40;
  long long stag = (argc>6)?atoll(argv[6]):(long long)20000; /* iters w/o run improvement before restart */
  if(argc>7) outfile=argv[7];
  if(mode==1) nfree=n/2; else nfree=n;
  if(rs==0) rs=88172645463325252ULL;
  double t0=now();
  long long iters=0, restarts=0;
  int tabuUntil[MAXN+2];
  int8_t curf[MAXN];
  int runBestE; long long runBestIt;
  while(now()-t0 < tlimit){
    randomInit();
    memset(tabuUntil,0,sizeof(tabuUntil));
    runBestE=E; runBestIt=iters; restarts++;
    int stagn=0;
    while(1){
      if((iters&255)==0 && now()-t0>=tlimit) goto done;
      iters++;
      int bestc=-1, bestd=INT_MAX;
      if(mode==0){
        for(int j=1;j<=n;j++){
          int d=delta1(j);
          if(tabuUntil[j]>(int)iters && E+d>=bestE) continue;
          if(d<bestd){bestd=d;bestc=j;}
          else if(d==bestd && (rnd()&1)) bestc=j;
        }
        if(bestc<0) bestc=1+rndi(n);
        apply1(bestc);
        tabuUntil[bestc]=(int)iters+tenBase+rndi(tenRange+1);
      } else {
        int m=n/2;
        for(int j=1;j<=m;j++){
          int d=delta2(j,n+1-j);
          if(tabuUntil[j]>(int)iters && E+d>=bestE) continue;
          if(d<bestd){bestd=d;bestc=j;}
          else if(d==bestd && (rnd()&1)) bestc=j;
        }
        if(bestc<0) bestc=1+rndi(m);
        apply2(bestc,n+1-bestc);
        tabuUntil[bestc]=(int)iters+tenBase+rndi(tenRange+1);
      }
      if(E<runBestE){ runBestE=E; runBestIt=iters; stagn=0; } else stagn++;
      if(E<bestE){
        bestE=E;
        for(int i=1;i<=n;i++) besta[i]=A[OFF+i];
        savebest();
        fprintf(stderr,"[mode%d] new best E=%d it=%lld t=%.1f\n",mode,bestE,iters,now()-t0);
      }
      if(stagn>stag) break;
    }
  }
done:
  fprintf(stderr,"[mode%d] done iters=%lld restarts=%lld bestE=%d time=%.1f\n",mode,iters,restarts,bestE,now()-t0);
  printf("%d\n",bestE);
  return 0;
}
