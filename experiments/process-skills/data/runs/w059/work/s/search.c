#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 178
static int a[N];
static int C[N];
static long long E;
static int best_a[N];
static long long bestE;
static const char *BESTPATH = "/work/best.txt";

static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rnd01(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0);}
static inline int rndint(int m){ return (int)(rnd64()%(unsigned long long)m);}

static void computeE(void){ E=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;} }

static inline long long dflip(int j){
  long long d=0; int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0;
    if(j+k<N) s+=a[j+k];
    if(j-k>=0) s+=a[j-k];
    int dk=-2*aj*s;
    d += 2LL*C[k]*dk + (long long)dk*dk;
  }
  return d;
}
static inline void doflip(int j,long long d){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0;
    if(j+k<N) s+=a[j+k];
    if(j-k>=0) s+=a[j-k];
    C[k]-=2*aj*s;
  }
  a[j]=-aj; E+=d;
}
static void savebest(void){
  FILE*f=fopen(BESTPATH,"w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void record(void){
  if(E<bestE){bestE=E;memcpy(best_a,a,sizeof(a)); savebest();}
}

/* steepest descent: repeatedly apply best improving single flip */
static void descend(void){
  for(;;){
    long long bd=0; int bj=-1;
    for(int j=0;j<N;j++){ long long d=dflip(j); if(d<bd){bd=d;bj=j;} }
    if(bj<0) return;
    doflip(bj,bd);
    record();
  }
}

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static int legsym(int i,int p){ /* i in 0..p-1 */
  if(i==0) return 1;
  int r=1; long long x=i;
  /* Euler criterion via repeated squaring */
  long long b=x%p, e=(p-1)/2, res=1;
  while(e){ if(e&1) res=res*b%p; b=b*b%p; e>>=1; }
  r = (res==1)?1:-1;
  return r;
}

int main(int argc,char**argv){
  const char*mode = argc>1?argv[1]:"sa";
  double budget = argc>2?atof(argv[2]):10.0;
  rs = (unsigned long long)(argc>3?atoll(argv[3]):12345) * 2654435761ULL + 88172645463325252ULL;
  if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<10;i++) rnd64();
  bestE = (long long)1<<62;
  double t0=now();

  if(strcmp(mode,"leg")==0){
    /* enumerate rotated Legendre of prime p=179, truncate to 178, both signs, both truncation ends */
    int p=179;
    int L[179];
    for(int i=0;i<p;i++) L[i]=legsym(i,p);
    for(int r=0;r<p;r++){
      int tmp[179];
      for(int i=0;i<p;i++) tmp[i]=L[(i+r)%p];
      for(int sgn=0;sgn<2;sgn++){
        for(int tr=0;tr<2;tr++){
          for(int i=0;i<N;i++) a[i]=sgn? -tmp[tr? i : i+1] : tmp[tr? i : i+1];
          computeE(); record();
        }
      }
    }
    fprintf(stderr,"leg best E=%lld\n",bestE);
    return 0;
  }

  if(strcmp(mode,"ils")==0){
    long long restarts=0;
    while(now()-t0 < budget){
      for(int i=0;i<N;i++) a[i] = (rnd64()&1)?1:-1;
      computeE(); record();
      descend();
      /* iterated local search */
      int stall=0;
      while(now()-t0 < budget){
        long long saveE=E; int save_a[N]; memcpy(save_a,a,sizeof(a)); int saveC[N]; memcpy(saveC,C,sizeof(C));
        int q=1+rndint(3);
        for(int t=0;t<q;t++){ int j=rndint(N); doflip(j,dflip(j)); }
        descend();
        if(E<=saveE){ stall=0; }
        else { stall++; if(stall>3){ /* accept anyway with some prob, else revert */ 
                 if(rnd01()<0.5){ memcpy(a,save_a,sizeof(a)); memcpy(C,saveC,sizeof(C)); E=saveE; stall=0; } else stall=0; } }
      }
      restarts++;
    }
    fprintf(stderr,"ils restarts=%lld best E=%lld\n",restarts,bestE);
    return 0;
  }

  /* simulated annealing with restarts */
  double T0 = argc>4?atof(argv[4]):40.0;
  double T1 = argc>5?atof(argv[5]):0.5;
  long long steps = argc>6?atoll(argv[6]):2000000;
  long long rounds=0;
  while(now()-t0 < budget){
    for(int i=0;i<N;i++) a[i] = (rnd64()&1)?1:-1;
    computeE(); record();
    double lt0=log(T0), lt1=log(T1);
    for(long long t=0;t<steps;t++){
      double T = exp(lt0 + (lt1-lt0)*((double)t/(double)steps));
      int j=rndint(N);
      long long d=dflip(j);
      if(d<=0 || rnd01() < exp(-(double)d/T)) { doflip(j,d); record(); }
      if((t&1023)==0 && now()-t0>budget) break;
    }
    rounds++;
  }
  fprintf(stderr,"sa rounds=%lld best E=%lld\n",rounds,bestE);
  return 0;
}
