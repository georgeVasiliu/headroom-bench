#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <time.h>

#define N 178
#define H (N/2)
#define PAD N
static int a[N];
static int b[3*N];
static int C[N];
static int G[N], Hh[N];
static int dl[N];
static long long E;
static int bestA[N];
static long long bestE = LLONG_MAX;
static long long iters=0;
static double cum[N+2];

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static void computeAll(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<N;k++) E += (long long)C[k]*C[k];
}
static void setSeq(void){ memset(b,0,sizeof(b)); for(int i=0;i<N;i++) b[PAD+i]=a[i]; }
static void saveBest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"best E=%lld merit=%.4f score=%lld iters=%lld\n", bestE, 178.0*178.0/(2.0*(double)bestE), 15842000000LL/bestE, iters);
}
static void scanAll(void){
  for(int i=0;i<N;i++){G[i]=0;Hh[i]=0;}
  for(int k=1;k<N;k++){
    int ck=C[k];
    const int*p1=b+PAD-k, *p2=b+PAD+k;
    for(int i=0;i<N;i++){ int s=p1[i]+p2[i]; G[i]+=ck*s; Hh[i]+=s*s; }
  }
  for(int i=0;i<N;i++) dl[i] = -4*a[i]*G[i]+4*Hh[i];
}
static inline void applyFlip(int i,long long d){
  int ai=a[i]; const int*bb=b+PAD;
  for(int k=1;k<N;k++){ C[k] += -2*ai*(bb[i-k]+bb[i+k]); }
  a[i]=-ai; b[PAD+i]=-ai; E+=d;
}
static void expandSkew(void){
  for(int i=1;i<=H;i++){ int j=N+1-i; int sign=((i+1)%2==0)?1:-1; a[j-1]=sign*a[i-1]; }
}
static inline long long deltaPair(int i,int j){
  int ai=a[i],aj=a[j]; const int*bb=b+PAD;
  int k0=j-i; if(k0<0)k0=-k0;
  long long d=0;
  for(int k=1;k<N;k++){
    int dc=-2*ai*(bb[i-k]+bb[i+k])-2*aj*(bb[j-k]+bb[j+k]);
    if(k==k0) dc+=4*ai*aj;
    d += 2LL*C[k]*dc + (long long)dc*dc;
  }
  return d;
}
static inline void applyPair(int i,int j){
  int ai=a[i],aj=a[j]; const int*bb=b+PAD;
  int k0=j-i; if(k0<0)k0=-k0;
  for(int k=1;k<N;k++){
    int dc=-2*ai*(bb[i-k]+bb[i+k])-2*aj*(bb[j-k]+bb[j+k]);
    if(k==k0) dc+=4*ai*aj;
    C[k]+=dc;
  }
  a[i]=-ai; b[PAD+i]=-ai; a[j]=-aj; b[PAD+j]=-aj;
  E=0; for(int k=1;k<N;k++) E += (long long)C[k]*C[k];
}
/* quickselect: k-th largest (0-based) among dl[0..n-1] using idx array */
static void sortIdx(int*idx,int n){
  /* simple: bucket-free insertion of top 40 then rest unsorted */
  int m = n<40?n:40;
  for(int t=0;t<m;t++){
    int bi=t;
    for(int s=t+1;s<n;s++) if(dl[idx[s]]>dl[idx[bi]]) bi=s;
    int tmp=idx[t]; idx[t]=idx[bi]; idx[bi]=tmp;
  }
}
int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1;
  int mode=(argc>2&&argv[2][0]=='s')?1:0;
  int algo=(argc>2&&argv[2][1]=='e')?1:0; /* 0 tabu, 1 eo */
  double tlimit=argc>3?atof(argv[3]):30.0;
  int tenureBase=argc>4?atoi(argv[4]):12;
  long long stagLimit=argc>5?atoll(argv[5]):150000;
  double tau=argc>6?atof(argv[6]):1.4;
  rs ^= (unsigned long long)seed*0x9E3779B97F4A7C15ULL;
  for(int i=0;i<20;i++) rnd();
  clock_t t0=clock();
  int NV=mode?H:N;
  int tabu[N];
  /* EO cumulative distribution over ranks 1..40 */
  int KR=40; double wsum=0; double w[64];
  for(int k=1;k<=KR;k++){ w[k]=pow((double)k,-tau); wsum+=w[k]; }
  double c=0; cum[0]=0;
  for(int k=1;k<=KR;k++){ c+=w[k]/wsum; cum[k]=c; }
  int restarts=0;
  while(1){
    for(int i=0;i<NV;i++) a[i]=(rnd()&1)?1:-1;
    a[0]=1;
    if(mode) expandSkew();
    setSeq(); computeAll();
    long long runBest=E; long long stag=0;
    for(int i=0;i<N;i++) tabu[i]=0;
    while(1){
      iters++;
      if(!mode){
        scanAll();
        if(algo==0){
          long long bd=LLONG_MAX; int bi=-1;
          int it=(int)(iters&0x7fffffff);
          for(int i=0;i<N;i++){
            long long d=dl[i];
            if(tabu[i]>it && E+d>=runBest) continue;
            if(d<bd){bd=d;bi=i;}
          }
          applyFlip(bi,bd);
          tabu[bi]=it+tenureBase+(int)(rnd()%9);
        } else {
          int idx[N]; for(int i=0;i<N;i++) idx[i]=i;
          sortIdx(idx,N);
          double u=rndd(); int k=1; while(k<KR && cum[k]<u) k++;
          int bi=idx[k-1];
          applyFlip(bi,dl[bi]);
        }
      } else {
        long long bd=LLONG_MAX; int bi=-1,bj=-1;
        if(algo==0){
          int it=(int)(iters&0x7fffffff);
          for(int i=0;i<H;i++){
            int j=N-1-i; long long d=deltaPair(i,j);
            if(tabu[i]>it && E+d>=runBest) continue;
            if(d<bd){bd=d;bi=i;bj=j;}
          }
          applyPair(bi,bj); tabu[bi]=it+tenureBase+(int)(rnd()%9);
        } else {
          long long pd[H]; int idx[H];
          for(int i=0;i<H;i++){ idx[i]=i; pd[i]=deltaPair(i,N-1-i); }
          for(int t=0;t<(H<40?H:40);t++){
            int bi=t; for(int s=t+1;s<H;s++) if(pd[idx[s]]>pd[idx[bi]]) bi=s;
            int tmp=idx[t]; idx[t]=idx[bi]; idx[bi]=tmp;
          }
          double u=rndd(); int k=1; while(k<KR&&k<H&&cum[k]<u) k++;
          int i=idx[k-1]; applyPair(i,N-1-i);
        }
      }
      if((iters%200000)==0) fprintf(stderr,"it=%lld E=%lld runBest=%lld\n",iters,E,runBest);
      if(E<runBest){
        runBest=E; stag=0;
        if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));saveBest();}
      } else stag++;
      if(stag>stagLimit) break;
      if((iters&4095)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) goto done;
    }
    restarts++;
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
  }
 done:
  fprintf(stderr,"done. restarts=%d best E=%lld merit=%.4f iters=%lld\n",restarts,bestE,178.0*178.0/(2.0*(double)bestE),iters);
  return 0;
}
