#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178

static int a[N], C[N], S[N], delta[N], tabu[N];
static long E;

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

static void recompute(void){
  E=0;
  for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];C[k]=s;E+=(long)s*s;}
  for(int j=0;j<N;j++){int m=(j<N-1-j)?j:N-1-j;int s=0;for(int k=1;k<=m;k++)s+=a[j+k]*a[j-k];S[j]=s;}
}

static inline void computeDeltas(void){
  const int base=4*(N-1);
  for(int j=0;j<N;j++){
    int T=0;
    const int *aj=a+j;
    for(int k=1;k<N-j;k++) T+=C[k]*aj[k];
    for(int k=1;k<=j;k++) T+=C[k]*aj[-k];
    delta[j]=-4*a[j]*T+base+8*S[j];
  }
}

static inline void doFlip(int t){
  int at=a[t];
  for(int k=1;k<N;k++){
    int s=0;
    if(t+k<N) s+=a[t+k];
    if(t-k>=0) s+=a[t-k];
    int d=-2*at*s;
    E+=2*(long)C[k]*d+(long)d*d;
    C[k]+=d;
  }
  int lo=(t+1)/2, hi=(t+N-1)/2;
  for(int j=lo;j<=hi;j++){
    if(j==t) continue;
    int idx=2*j-t;
    if(idx>=0&&idx<N) S[j]-=2*at*a[idx];
  }
  a[t]=-at;
}

static long bestE;
static int besta[N];
static char outfile[256]="best.txt";

static void saveBest(void){
  FILE *f=fopen(outfile,"w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
  double tlimit = (argc>1)? atof(argv[1]) : 30.0;
  if(argc>2) strncpy(outfile,argv[2],255);
  rs = (argc>3)? strtoull(argv[3],0,10) : 88172645463325252ULL;
  if(!rs) rs=12345;
  for(int i=0;i<20;i++) xr();
  double t0=now();
  bestE=1L<<60;
  long totalIter=0;
  int run=0;
  while(now()-t0 < tlimit){
    run++;
    /* random init */
    for(int i=0;i<N;i++) a[i] = (xr()&1)?1:-1;
    a[0]=1;
    recompute();
    for(int i=0;i<N;i++) tabu[i]=0;
    long it=0, lastImp=0;
    long maxIter = 200000;
    while(it<maxIter){
      it++; totalIter++;
      computeDeltas();
      int bj=-1, bd=1<<30;
      for(int j=0;j<N;j++){
        int d=delta[j];
        if(tabu[j]>it){
          /* tabu: only allow if aspiration (beats best) */
          if(!(E+d<bestE)) continue;
        }
        if(d<bd){bd=d;bj=j;}
      }
      if(bj<0){
        /* all tabu: pick best overall */
        for(int j=0;j<N;j++) if(delta[j]<bd){bd=delta[j];bj=j;}
      }
      doFlip(bj);
      int ten = 5 + rnd(10);
      tabu[bj]=it+ten;
      if(E<bestE){
        bestE=E; memcpy(besta,a,sizeof(a)); saveBest();
        lastImp=it;
        fprintf(stderr,"run %d it %ld E=%ld time %.1f\n",run,it,bestE,now()-t0);
      }
      if(it-lastImp > 20000) break;
    }
  }
  printf("best E=%ld iters=%ld runs=%d\n",bestE,totalIter,run);
  saveBest();
  return 0;
}
