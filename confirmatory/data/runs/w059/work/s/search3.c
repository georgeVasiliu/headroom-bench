#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 178
#define PN (3*N)
static int aa[PN];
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
static void legseed(void){
  int p=179, L[179];
  for(int i=0;i<p;i++) L[i]=legsym(i,p);
  for(int r=0;r<p;r++) for(int sgn=0;sgn<2;sgn++) for(int tr=0;tr<2;tr++){
    for(int i=0;i<N;i++){ int v=L[(i+r+(tr?0:1))%p]; aa[N+i]= sgn?-v:v; }
    computeE(); record();
  }
}

/* tabu search run for given wall-clock deadline; starts from current a */
static void tabu_run(double deadline, long long *iters){
  int tabu[N]; memset(tabu,0,sizeof(tabu));
  long long runbest=E;
  int noimp=0;
  for(long long it=1;;it++){
    long long bd=(long long)1<<62; int bj=-1;
    for(int j=0;j<N;j++){
      long long d=dflip(j);
      if(tabu[j]>=it && E+d>=runbest) continue;
      if(d<bd){bd=d;bj=j;}
    }
    if(bj<0) break;
    doflip(bj,bd);
    tabu[bj]=it+4+rndint(9);
    if(E<runbest){ runbest=E; noimp=0; record(); } else noimp++;
    (*iters)++;
    if(noimp>2000+rndint(2000)) break;
    if((it&31)==0 && now()>deadline) break;
  }
  descend();
}

static void sa_run(double deadline,double T0,double T1,long long steps,long long *iters){
  double lt0=log(T0), lt1=log(T1);
  for(long long t=0;t<steps;t++){
    double T=exp(lt0+(lt1-lt0)*((double)t/(double)steps));
    int j=rndint(N);
    long long d=dflip(j);
    if(d<=0||rnd01()<exp(-(double)d/T)){ doflip(j,d); record(); }
    (*iters)++;
    if((t&4095)==0 && now()>deadline) return;
  }
}

int main(int argc,char**argv){
  const char*mode = argc>1?argv[1]:"tabu";
  double budget = argc>2?atof(argv[2]):10.0;
  rs = (unsigned long long)(argc>3?atoll(argv[3]):12345)*2654435761ULL + 88172645463325252ULL;
  if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<10;i++) rnd64();
  bestE = (long long)1<<62;
  memset(aa,0,sizeof(aa));
  double t0=now();
  legseed();
  long long legE=bestE;
  long long iters=0;
  double deadline=t0+budget;

  if(strcmp(mode,"tabu")==0){
    long long runs=0;
    while(now()<deadline){
      if(runs%3==2 && bestE<((long long)1<<61)){ loadbest();
        int q=3+rndint(6); for(int t=0;t<q;t++){int j=rndint(N); doflip(j,dflip(j));}
      } else {
        for(int i=0;i<N;i++) aa[N+i]=(rnd64()&1)?1:-1;
        computeE(); record();
      }
      tabu_run(deadline,&iters);
      runs++;
    }
    fprintf(stderr,"tabu runs=%lld iters=%lld legE=%lld bestE=%lld\n",runs,iters,legE,bestE);
  } else if(strcmp(mode,"sa")==0){
    double T0=argc>4?atof(argv[4]):10.0, T1=argc>5?atof(argv[5]):0.2;
    long long steps=argc>6?atoll(argv[6]):3000000;
    long long runs=0;
    while(now()<deadline){
      if(runs%2==1 && bestE<((long long)1<<61)) loadbest();
      else { for(int i=0;i<N;i++) aa[N+i]=(rnd64()&1)?1:-1; computeE(); record(); }
      sa_run(deadline,T0,T1,steps,&iters);
      runs++;
    }
    fprintf(stderr,"sa runs=%lld iters=%lld legE=%lld bestE=%lld\n",runs,iters,legE,bestE);
  }
  return 0;
}
