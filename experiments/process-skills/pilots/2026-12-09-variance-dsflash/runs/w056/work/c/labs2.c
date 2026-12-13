#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <time.h>

#define N 178
#define H (N/2)   /* 89 free vars in skew mode */

static int a[N];
static int b[3*N];
static int C[N];
static long long E;
static int bestA[N];
static long long bestE = LLONG_MAX;
static long long iters=0;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static void computeAll(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<N;k++) E += (long long)C[k]*C[k];
}
static inline long long deltaF(int i){
  int ai=a[i]; int *bb=b+N; long long d=0;
  for(int k=1;k<N;k++){ int dc = -2*ai*(bb[i-k]+bb[i+k]); d += 2LL*C[k]*dc + (long long)dc*dc; }
  return d;
}
static inline void applyFlip(int i, long long d){
  int ai=a[i]; int *bb=b+N;
  for(int k=1;k<N;k++){ int dc=-2*ai*(bb[i-k]+bb[i+k]); C[k]+=dc; }
  a[i]=-ai; b[N+i]=-ai; E+=d;
}
static void saveBest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"best E=%lld merit=%.4f score=%lld iters=%lld\n", bestE, 178.0*178.0/(2.0*(double)bestE), 15842000000LL/bestE, iters);
}
static void setSeq(void){
  memset(b,0,sizeof(b));
  for(int i=0;i<N;i++) b[N+i]=a[i];
}
/* skew: a[N+1-i]=(-1)^(i+1) a[i] for i=1..N/2 (1-indexed) */
static void expandSkew(void){
  for(int i=1;i<=H;i++){
    int j = N+1-i; /* 1-indexed */
    int sign = ((i+1)%2==0)?1:-1;
    a[j-1] = sign*a[i-1];
  }
}
static inline void deltaPair(int i,int j,long long *dd,int *dcout){
  int ai=a[i], aj=a[j]; int *bb=b+N;
  int k0 = j-i; if(k0<0) k0=-k0;
  long long d=0;
  for(int k=1;k<N;k++){
    int dc = -2*ai*(bb[i-k]+bb[i+k]) - 2*aj*(bb[j-k]+bb[j+k]);
    if(k==k0) dc += 4*ai*aj;
    dcout[k]=dc;
    d += 2LL*C[k]*dc + (long long)dc*dc;
  }
  *dd=d;
}
static void applyPair(int i,int j,const int*dc,long long d){
  for(int k=1;k<N;k++) C[k]+=dc[k];
  a[i]=-a[i]; b[N+i]=a[i];
  a[j]=-a[j]; b[N+j]=a[j];
  E+=d;
}

int main(int argc,char**argv){
  int seed = argc>1?atoi(argv[1]):1;
  int mode = (argc>2 && argv[2][0]=='s')?1:0;   /* s = skew */
  double tlimit = argc>3?atof(argv[3]):30.0;
  rs ^= (unsigned long long)seed * 0x9E3779B97F4A7C15ULL;
  for(int i=0;i<20;i++) rnd();
  clock_t t0=clock();
  int NV = mode?H:N;
  int dcbuf[N];

  /* ---- simulated annealing, repeated with restarts ---- */
  while(1){
    for(int i=0;i<NV;i++) a[i]=(rnd()&1)?1:-1;
    a[0]=1;
    if(mode) expandSkew();
    setSeq(); computeAll();
    long long curBest=E;
    double T = 3.0;
    long long total = 4000000LL;
    for(long long step=0; step<total; step++){
      iters++;
      if((step&1023)==0){
        double frac=(double)step/total;
        T = 4.0*pow(0.02/4.0, frac);
        if((step&65535)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit){ goto done; }
      }
      int i = (int)(rnd()%(unsigned)NV);
      if(mode){
        int j = N-1-i;
        long long d; deltaPair(i,j,&d,dcbuf);
        if(d<=0 || rndd() < exp(-(double)d/T)) applyPair(i,j,dcbuf,d);
      } else {
        long long d = deltaF(i);
        if(d<=0 || rndd() < exp(-(double)d/T)) applyFlip(i,d);
      }
      if(E<curBest){ curBest=E; if(E<bestE){bestE=E; memcpy(bestA,a,sizeof(a)); saveBest();} }
    }
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
  }
 done:
  fprintf(stderr,"final best E=%lld merit=%.4f\n",bestE,178.0*178.0/(2.0*(double)bestE));
  return 0;
}
