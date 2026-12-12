#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 178
#define PN (3*N)
static int aa[PN];      /* padded: aa[N+i] = a[i], zeros elsewhere */
static int C[N];
static long long E;
static int best_a[N];
static long long bestE;
static const char *BESTPATH = "/work/best.txt";

static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rnd01(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0);}
static inline int rndint(int m){ return (int)(rnd64()%(unsigned long long)m);}

static void computeE(void){
  E=0;
  for(int k=1;k<N;k++){int c=0;const int*a1=aa+N;for(int i=0;i+k<N;i++)c+=a1[i]*a1[i+k];C[k]=c;E+=(long long)c*c;}
}
static inline long long dflip(int j){
  const int *p=aa+N+j;
  long long d=0;
  for(int k=1;k<N;k++){
    int dk=-2*p[0]*(p[k]+p[-k]);
    d += 2LL*C[k]*dk + (long long)dk*dk;
  }
  return d;
}
static inline void doflip(int j,long long d){
  int *p=aa+N+j;
  for(int k=1;k<N;k++) C[k] -= 2*p[0]*(p[k]+p[-k]);
  p[0]=-p[0]; E+=d;
}
static void savebest(void){
  FILE*f=fopen(BESTPATH,"w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(aa[N+i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void record(void){
  if(E<bestE){bestE=E;memcpy(best_a,aa+N,N*sizeof(int)); savebest();}
}
static void loadbest(void){ memcpy(aa+N,best_a,N*sizeof(int)); computeE(); }
static void setfromstr(const char*s){
  for(int i=0;i<N;i++) aa[N+i] = (s[i]=='+')?1:-1;
  computeE();
}
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static void descend(void){
  for(;;){
    long long bd=0; int bj=-1;
    for(int j=0;j<N;j++){ long long d=dflip(j); if(d<bd){bd=d;bj=j;} }
    if(bj<0) return;
    doflip(bj,bd); record();
  }
}
static int legsym(int i,int p){
  if(i==0) return 1;
  long long b=i%p, e=(p-1)/2, res=1;
  while(e){ if(e&1) res=res*b%p; b=b*b%p; e>>=1; }
  return (res==1)?1:-1;
}

int main(int argc,char**argv){
  const char*mode = argc>1?argv[1]:"sa";
  double budget = argc>2?atof(argv[2]):10.0;
  rs = (unsigned long long)(argc>3?atoll(argv[3]):12345)*2654435761ULL + 88172645463325252ULL;
  if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<10;i++) rnd64();
  bestE = (long long)1<<62;
  double t0=now();
  memset(aa,0,sizeof(aa));

  if(strcmp(mode,"leg")==0){
    int p=179, L[179];
    for(int i=0;i<p;i++) L[i]=legsym(i,p);
    for(int r=0;r<p;r++) for(int sgn=0;sgn<2;sgn++) for(int tr=0;tr<2;tr++){
      for(int i=0;i<N;i++){ int v=L[(i+r+(tr?0:1))%p]; aa[N+i]= sgn?-v:v; }
      computeE(); record();
    }
    fprintf(stderr,"leg best E=%lld\n",bestE); return 0;
  }

  if(strcmp(mode,"ils")==0){
    long long restarts=0;
    while(now()-t0<budget){
      for(int i=0;i<N;i++) aa[N+i]=(rnd64()&1)?1:-1;
      computeE(); record(); descend();
      long long cur=E;
      while(now()-t0<budget){
        int q=1+rndint(4);
        for(int t=0;t<q;t++){int j=rndint(N); doflip(j,dflip(j));}
        descend();
        if(E<=cur) cur=E; else { if(rnd01()<0.3) cur=E; else { /* keep anyway sometimes */ cur=E; } }
        if(E>cur+200){ loadbest(); descend(); }
      }
      restarts++;
    }
    fprintf(stderr,"ils restarts=%lld best E=%lld\n",restarts,bestE); return 0;
  }

  if(strcmp(mode,"tabu")==0){
    /* tabu search on single flips */
    long long iters=0;
    while(now()-t0<budget){
      for(int i=0;i<N;i++) aa[N+i]=(rnd64()&1)?1:-1;
      computeE(); record();
      int tabu[N]; memset(tabu,0,sizeof(tabu));
      long long noimp=0;
      for(long long it=0;;it++){
        long long bd=(long long)1<<62; int bj=-1;
        for(int j=0;j<N;j++){
          long long d=dflip(j);
          int isTabu = tabu[j]>it;
          if(isTabu && E+d>=bestE) continue;
          if(d<bd){bd=d;bj=j;}
        }
        if(bj<0) break;
        doflip(bj,bd); record();
        tabu[bj]=it+5+rndint(8);
        if(E<bestE-0) noimp++;
        if(++noimp>3000) break;
        iters++;
        if((it&63)==0 && now()-t0>budget) break;
      }
    }
    fprintf(stderr,"tabu iters=%lld best E=%lld\n",iters,bestE); return 0;
  }

  /* SA */
  double T0 = argc>4?atof(argv[4]):40.0;
  double T1 = argc>5?atof(argv[5]):0.5;
  long long steps = argc>6?atoll(argv[6]):2000000;
  int usebest = argc>7?atoi(argv[7]):0;
  long long rounds=0;
  while(now()-t0<budget){
    if(usebest && bestE<((long long)1<<61)) loadbest(); else {
      for(int i=0;i<N;i++) aa[N+i]=(rnd64()&1)?1:-1;
      computeE();
    }
    record();
    double lt0=log(T0), lt1=log(T1);
    for(long long t=0;t<steps;t++){
      double T=exp(lt0+(lt1-lt0)*((double)t/(double)steps));
      int j=rndint(N);
      long long d=dflip(j);
      if(d<=0||rnd01()<exp(-(double)d/T)){ doflip(j,d); record(); }
      if((t&4095)==0 && now()-t0>budget) break;
    }
    rounds++;
  }
  fprintf(stderr,"sa rounds=%lld best E=%lld\n",rounds,bestE); return 0;
}
