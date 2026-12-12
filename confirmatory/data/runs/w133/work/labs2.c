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
  fputc('\n',f); fclose(f);
}
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

/* params */
static int tlo=5, thi=15, stagMul=100, mode=1, kickLo=3, kickHi=12;

/* run tabu search from current a (already loaded, recomputed). returns after stagnation */
static void tsRun(long *iterp, double t0, double tlimit){
  long it=0, lastImp=0;
  long stag = (long)stagMul*N;
  for(int i=0;i<N;i++) tabu[i]=0;
  while(it<stag){
    it++; (*iterp)++;
    computeDeltas();
    int bj=-1, bd=1<<30;
    for(int j=0;j<N;j++){
      int d=delta[j];
      if(tabu[j]>it && !(E+d<bestE)) continue;
      if(d<bd){bd=d;bj=j;}
    }
    if(bj<0){ for(int j=0;j<N;j++) if(delta[j]<bd){bd=delta[j];bj=j;} }
    doFlip(bj);
    tabu[bj]=it+tlo+rnd(thi-tlo+1);
    if(E<bestE){
      bestE=E; memcpy(besta,a,sizeof(a)); saveBest(); lastImp=it;
      fprintf(stderr,"E=%ld t=%.2f\n",bestE,now()-t0);
    }
    if(it-lastImp>stag) break;
    if((it&1023)==0 && now()-t0>tlimit) return;
  }
}

int main(int argc,char**argv){
  double tlimit = (argc>1)? atof(argv[1]) : 30.0;
  if(argc>2) strncpy(outfile,argv[2],255);
  rs = (argc>3)? strtoull(argv[3],0,10) : 88172645463325252ULL;
  if(argc>4) tlo=atoi(argv[4]);
  if(argc>5) thi=atoi(argv[5]);
  if(argc>6) stagMul=atoi(argv[6]);
  if(argc>7) mode=atoi(argv[7]);
  if(argc>8) kickLo=atoi(argv[8]);
  if(argc>9) kickHi=atoi(argv[9]);
  if(!rs) rs=12345;
  for(int i=0;i<20;i++) xr();
  double t0=now();
  bestE=1L<<60;
  long totalIter=0;
  for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
  recompute();
  /* initial greedy-ish: run ts once */
  tsRun(&totalIter,t0,tlimit);
  while(now()-t0<tlimit){
    /* pick start */
    int useBest = (mode==1) || (mode==2 && (rnd(100)<70));
    if(useBest && bestE < (1L<<59)){
      memcpy(a,besta,sizeof(a));
      int k=kickLo+rnd(kickHi-kickLo+1);
      for(int i=0;i<k;i++){ int j=rnd(N); a[j]=-a[j]; }
    } else {
      for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
    }
    a[0]=1;
    recompute();
    tsRun(&totalIter,t0,tlimit);
  }
  fprintf(stderr,"final E=%ld iters=%ld\n",bestE,totalIter);
  saveBest();
  return 0;
}
