#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 178
#define PN (3*N+8)
static int aa[PN];          /* padded: aa[N+i]=a[i], zeros elsewhere */
static int C[N];
static int D[N];
static long long E;
static int best_a[N];
static long long bestE;
static const char *BESTPATH = "/work/best.txt";

static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rnd01(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0);}
static inline int rndint(int m){ return (int)(rnd64()%(unsigned long long)m);}

static void computeE(void){
  E=0; const int*a1=aa+N;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a1[i]*a1[i+k];C[k]=c;E+=(long long)c*c;}
}
/* all single-flip deltas at once (vectorizable) */
static inline void all_deltas(int *d){
  const int *p=aa+N;
  for(int j=0;j<N;j++) d[j]=0;
  for(int k=1;k<N;k++){
    const int ck=C[k]; const int *pp=p+k, *pm=p-k;
    for(int j=0;j<N;j++){
      int dk = -2*p[j]*(pp[j]+pm[j]);
      d[j] += 2*ck*dk + dk*dk;
    }
  }
}
static inline void doflip(int j){
  int *p=aa+N+j; int aj=p[0]; long long d=0;
  for(int k=1;k<N;k++){
    int dk=-2*aj*(p[k]+p[-k]);
    d += 2LL*C[k]*dk + (long long)dk*dk;
    C[k]+=dk;
  }
  p[0]=-p[0]; E+=d;
}
static void savebest(void){
  FILE*f=fopen(BESTPATH,"w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(aa[N+i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void record(void){ if(E<bestE){bestE=E;memcpy(best_a,aa+N,N*sizeof(int)); savebest();} }
static void loadbest(void){ memcpy(aa+N,best_a,N*sizeof(int)); computeE(); }
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void descend(void){
  for(;;){
    all_deltas(D);
    int bj=-1,bd=0;
    for(int j=0;j<N;j++) if(D[j]<bd){bd=D[j];bj=j;}
    if(bj<0) return;
    doflip(bj); record();
  }
}
static int legsym(int i,int p){
  if(i==0) return 1;
  long long b=i%p, e=(p-1)/2, res=1;
  while(e){ if(e&1) res=res*b%p; b=b*b%p; e>>=1; }
  return (res==1)?1:-1;
}
static void legseed(void){
  int p=179, L[179];
  for(int i=0;i<p;i++) L[i]=legsym(i,p);
  for(int r=0;r<p;r++) for(int sgn=0;sgn<2;sgn++) for(int tr=0;tr<2;tr++){
    for(int i=0;i<N;i++){ int v=L[(i+r+(tr?0:1))%p]; aa[N+i]= sgn?-v:v; }
    computeE(); record();
  }
}
static void rndinit(void){ for(int i=0;i<N;i++) aa[N+i]=(rnd64()&1)?1:-1; computeE(); }

static long long tabu_run(double deadline,long long *iters,int tmin,int tmax,int patience){
  int tabu[N]; memset(tabu,0,sizeof(tabu));
  long long runbest=E; int noimp=0;
  for(long long it=1;;it++){
    all_deltas(D);
    int bj=-1,bd=1<<30;
    for(int j=0;j<N;j++){
      if(tabu[j]>=it && E+(long long)D[j]>=runbest) continue;
      if(D[j]<bd){bd=D[j];bj=j;}
    }
    if(bj<0) break;
    doflip(bj);
    tabu[bj]=it+tmin+rndint(tmax-tmin+1);
    if(E<runbest){ runbest=E; noimp=0; record(); } else noimp++;
    (*iters)++;
    if(noimp>patience) break;
    if((it&15)==0 && now()>deadline) break;
  }
  return runbest;
}

int main(int argc,char**argv){
  const char*mode = argc>1?argv[1]:"tabu";
  double budget = argc>2?atof(argv[2]):10.0;
  rs = (unsigned long long)(argc>3?atoll(argv[3]):12345)*2654435761ULL + 88172645463325252ULL;
  if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<10;i++) rnd64();
  bestE = (long long)1<<62;
  memset(aa,0,sizeof(aa));
  double t0=now(); double deadline=t0+budget;
  legseed();
  long long iters=0, runs=0;

  if(strcmp(mode,"tabu")==0){
    int tmin=argc>4?atoi(argv[4]):6, tmax=argc>5?atoi(argv[5]):18;
    int patience=argc>6?atoi(argv[6]):20000;
    while(now()<deadline){
      if(runs%4==3 && bestE<((long long)1<<61)){ loadbest(); int q=4+rndint(8); for(int t=0;t<q;t++) doflip(rndint(N)); }
      else rndinit();
      record();
      long long rb=tabu_run(deadline,&iters,tmin,tmax,patience);
      if(runs<8) fprintf(stderr,"run %lld rb=%lld\n",runs,rb);
      runs++;
    }
  } else if(strcmp(mode,"ils")==0){
    while(now()<deadline){
      if(runs%4==3 && bestE<((long long)1<<61)){ loadbest(); int q=4+rndint(8); for(int t=0;t<q;t++) doflip(rndint(N)); }
      else rndinit();
      record(); descend();
      long long cur=E;
      int stall=0;
      while(now()<deadline && stall<400){
        int q=1+rndint(3);
        for(int t=0;t<q;t++) doflip(rndint(N));
        descend();
        if(E<cur){ cur=E; stall=0; } else stall++;
        iters++;
        if(stall>0 && E>cur+50){ /* revert to current best-so-far region */ loadbest(); descend(); cur=E; }
      }
      runs++;
    }
  }
  fprintf(stderr,"%s runs=%lld iters=%lld bestE=%lld\n",mode,runs,iters,bestE);
  return 0;
}
