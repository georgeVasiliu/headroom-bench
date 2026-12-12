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
static int runbesta[MAXN+2];
static uint64_t rs;
static const char *outfile = "best.txt";
static int mode=0, nfree=178;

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
  int cross=ep*eq, delta=0;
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
  int cross=ep*eq, delta=0;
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
static void initFromBest(void){
  int8_t f[MAXN];
  for(int i=0;i<nfree;i++) f[i]=(int8_t)besta[i+1];
  buildFromFree(f);
}

int main(int argc,char**argv){
  mode      = (argc>1)?atoi(argv[1]):0;
  rs        = (argc>2)?strtoull(argv[2],0,10):12345;
  double tlimit = (argc>3)?atof(argv[3]):10.0;
  int tenBase   = (argc>4)?atoi(argv[4]):20;
  int tenRange  = (argc>5)?atoi(argv[5]):40;
  long long stag= (argc>6)?atoll(argv[6]):20000;
  int candCount = (argc>7)?atoi(argv[7]):0;
  int kick      = (argc>8)?atoi(argv[8]):0;
  if(argc>9) outfile=argv[9];
  if(mode==1) nfree=n/2; else nfree=n;
  if(rs==0) rs=88172645463325252ULL;
  double t0=now();
  long long iters=0, restarts=0;
  int tabuUntil[MAXN+2];
  int runBestE; long long runBestIt=0;
  int order[MAXN+2];
  while(now()-t0 < tlimit){
    int tb=tenBase, tr=tenRange;
    if(tenBase<0){ tb=4+rndi(13); tr=0; }
    int fromBest = ((kick==1||kick==2) && bestE<INT_MAX && (rnd()&1));
    if(fromBest){
      initFromBest();
      int nk = (kick==2)? (2+rndi(nfree/6)) : (nfree/8+1);
      for(int t=0;t<nk;t++){
        int i=1+rndi(nfree);
        if(mode==0){ apply1(i); }
        else { apply2(i,n+1-i); }
      }
    } else randomInit();
    memset(tabuUntil,0,sizeof(tabuUntil));
    runBestE=E; runBestIt=iters; restarts++;
    int stagn=0;
    while(1){
      if((iters&255)==0 && now()-t0>=tlimit) goto done;
      iters++;
      int bestc=-1, bestd=INT_MAX;
      if(mode==0){
        if(candCount<=0 || candCount>=n){
          for(int j=1;j<=n;j++){
            int d=delta1(j);
            if(tabuUntil[j]>(int)iters && E+d>=runBestE) continue;
            if(d<bestd){bestd=d;bestc=j;} else if(d==bestd && (rnd()&1)) bestc=j;
          }
        } else {
          for(int i=0;i<n;i++) order[i]=i+1;
          for(int i=0;i<candCount;i++){ int t=i+rndi(n-i); int tmp=order[i]; order[i]=order[t]; order[t]=tmp; }
          for(int i=0;i<candCount;i++){
            int j=order[i];
            int d=delta1(j);
            if(tabuUntil[j]>(int)iters && E+d>=runBestE) continue;
            if(d<bestd){bestd=d;bestc=j;} else if(d==bestd && (rnd()&1)) bestc=j;
          }
        }
        if(bestc<0) bestc=1+rndi(n);
        apply1(bestc);
        tabuUntil[bestc]=(int)iters+tb+(tr?rndi(tr+1):0);
      } else {
        int m=n/2;
        if(candCount<=0 || candCount>=m){
          for(int j=1;j<=m;j++){
            int d=delta2(j,n+1-j);
            if(tabuUntil[j]>(int)iters && E+d>=runBestE) continue;
            if(d<bestd){bestd=d;bestc=j;} else if(d==bestd && (rnd()&1)) bestc=j;
          }
        } else {
          for(int i=0;i<m;i++) order[i]=i+1;
          for(int i=0;i<candCount;i++){ int t=i+rndi(m-i); int tmp=order[i]; order[i]=order[t]; order[t]=tmp; }
          for(int i=0;i<candCount;i++){
            int j=order[i];
            int d=delta2(j,n+1-j);
            if(tabuUntil[j]>(int)iters && E+d>=runBestE) continue;
            if(d<bestd){bestd=d;bestc=j;} else if(d==bestd && (rnd()&1)) bestc=j;
          }
        }
        if(bestc<0) bestc=1+rndi(m);
        apply2(bestc,n+1-bestc);
        tabuUntil[bestc]=(int)iters+tb+(tr?rndi(tr+1):0);
      }
      if(E<runBestE){ runBestE=E; runBestIt=iters; stagn=0;
        for(int i=1;i<=n;i++) runbesta[i]=A[OFF+i];
      } else stagn++;
      if(E<bestE){
        bestE=E;
        for(int i=1;i<=n;i++) besta[i]=A[OFF+i];
        savebest();
        fprintf(stderr,"new best E=%d it=%lld t=%.1f\n",bestE,iters,now()-t0);
      }
      if(stagn>stag) break;
    }
  }
done:
  fprintf(stderr,"done iters=%lld restarts=%lld bestE=%d time=%.1f\n",iters,restarts,bestE,now()-t0);
  printf("%d\n",bestE);
  return 0;
}
