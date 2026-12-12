#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 256
static int N, H, fam;
static int a[MAXN], C[MAXN], S[MAXN], tabu[MAXN];
static long E;
static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }
static inline double drnd(void){ return (xr()>>11)*(1.0/9007199254740992.0); }

static void recompute(void){
  E=0;
  for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];C[k]=s;E+=(long)s*s;}
  for(int j=0;j<N;j++){int m=(j<N-1-j)?j:N-1-j;int s=0;for(int k=1;k<=m;k++)s+=a[j+k]*a[j-k];S[j]=s;}
}
static inline int singleDelta(int j){
  int T=0; const int *aj=a+j;
  for(int k=1;k<N-j;k++) T+=C[k]*aj[k];
  for(int k=1;k<=j;k++) T+=C[k]*aj[-k];
  return -4*a[j]*T+4*(N-1)+8*S[j];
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
static inline int moveQ(int i){ return fam ? (N-1-i) : i; }
static inline int moveDelta(int i){
  int p=i,q=moveQ(i);
  if(q==p) return singleDelta(p);
  int d1=singleDelta(p);
  doFlip(p); int d2=singleDelta(q); doFlip(p);
  return d1+d2;
}
static inline void applyMove(int i){
  int p=i,q=moveQ(i);
  doFlip(p); if(q!=p) doFlip(q);
}
static void setFromFree(const int *fr){
  if(!fam){ for(int i=0;i<N;i++) a[i]=fr[i]; return; }
  for(int i=0;i<N/2;i++){ a[i]=fr[i]; a[N-1-i] = ((N%2==0)? ((i&1)?1:-1) : ((i&1)?-1:1)) * fr[i]; }
  if(N%2) a[N/2]=fr[N/2];
}

static long bestE; static int besta[MAXN]; static char outfile[256]="best.txt";
static void saveBest(void){
  FILE *f=fopen(outfile,"w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static int tlo=5, thi=15, stagMul=200;
static long iters;

static void tsRun(double t0,double tlimit){
  long it=0,lastImp=0, stag=(long)stagMul*H;
  for(int i=0;i<H;i++) tabu[i]=0;
  while(it<stag){
    it++; iters++;
    int bd=1<<30, bi=-1;
    for(int i=0;i<H;i++){
      int d=moveDelta(i);
      if(tabu[i]>it && !(E+d<bestE)) continue;
      if(d<bd){bd=d;bi=i;}
    }
    if(bi<0){ for(int i=0;i<H;i++){int d=moveDelta(i); if(d<bd){bd=d;bi=i;}} }
    applyMove(bi);
    tabu[bi]=it+tlo+rnd(thi-tlo+1);
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); saveBest(); lastImp=it;
      fprintf(stderr,"TS E=%ld t=%.2f\n",bestE,now()-t0); }
    if(it-lastImp>stag) break;
    if((it&255)==0 && now()-t0>tlimit) return;
  }
}

/* simulated annealing */
static void saRun(double t0,double tlimit){
  double T0=6.0, T1=0.15;
  double tstart=now();
  double span=tlimit-(tstart-t0);
  if(span<=0) return;
  long total=(long)(span*400000.0/H); /* heuristic */
  long done=0;
  long chunk = 2000L*H;
  int stage=0;
  while(now()-t0<tlimit){
    double frac = (now()-tstart)/span;
    double T = T0*pow(T1/T0, frac);
    int maxd=60;
    static double tab[256];
    for(int d=0;d<=maxd;d++) tab[d]=exp(-(double)d/T);
    for(long s=0;s<chunk;s++){
      int i=rnd(H);
      int d=moveDelta(i);
      if(d<=0 || (d<=maxd && drnd()<tab[d])){
        applyMove(i);
        if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); saveBest();
          fprintf(stderr,"SA E=%ld t=%.2f T=%.3f\n",bestE,now()-t0,T); }
      }
    }
    done+=chunk; stage++;
  }
  (void)total;(void)done;(void)stage;
}

int main(int argc,char**argv){
  double tlimit=(argc>1)?atof(argv[1]):30.0;
  if(argc>2) strncpy(outfile,argv[2],255);
  rs=(argc>3)?strtoull(argv[3],0,10):88172645463325252ULL;
  if(argc>4) N=atoi(argv[4]); else N=178;
  if(argc>5) fam=atoi(argv[5]); else fam=1;
  int alg=(argc>6)?atoi(argv[6]):0;
  if(argc>7) tlo=atoi(argv[7]);
  if(argc>8) thi=atoi(argv[8]);
  if(argc>9) stagMul=atoi(argv[9]);
  const char *initfile = (argc>10)? argv[10] : NULL;
  if(!rs) rs=12345;
  for(int i=0;i<20;i++) xr();
  H = fam ? ((N%2)? (N/2+1) : N/2) : N;
  double t0=now();
  bestE=1L<<60; iters=0;
  int fr[MAXN];
  int haveInit=0;
  if(initfile){
    FILE *f=fopen(initfile,"r");
    if(f){
      int c,k=0;
      while((c=fgetc(f))!=EOF && k<N){ if(c=='+'){a[k++]=1;} else if(c=='-'){a[k++]=-1;} }
      fclose(f);
      if(k==N) haveInit=1;
    }
  }
  if(haveInit){
    /* project into family if needed: keep first half free bits */
    for(int i=0;i<H;i++) fr[i]=a[i];
    if(fam) setFromFree(fr);
    recompute();
  } else {
    for(int i=0;i<H;i++) fr[i]=(xr()&1)?1:-1;
    setFromFree(fr); recompute();
  }
  if(alg==1) saRun(t0,tlimit); else tsRun(t0,tlimit);
  while(now()-t0<tlimit){
    if(bestE<(1L<<59) && (rnd(100)<80)){
      memcpy(a,besta,sizeof(a));
      int k=2+rnd(H/6+2);
      for(int i=0;i<k;i++){ int p=rnd(H); if(fam){ a[p]=-a[p]; int q=moveQ(p); if(q!=p) a[q]=-a[q]; } else a[p]=-a[p]; }
      recompute();
    } else {
      for(int i=0;i<H;i++) fr[i]=(xr()&1)?1:-1;
      setFromFree(fr); recompute();
    }
    if(alg==1) saRun(t0,tlimit); else tsRun(t0,tlimit);
  }
  fprintf(stderr,"final E=%ld iters=%ld\n",bestE,iters);
  saveBest();
  return 0;
}
