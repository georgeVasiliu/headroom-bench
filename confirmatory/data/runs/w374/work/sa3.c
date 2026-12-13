#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 650
static int x[N+1];
static int kd[N+1], off[N+1];
static int *ps;
static long long fd[N+1];
static int divs[N+1][80], ndiv[N+1];
static long long E;
static int bestx[N+1];
static long long bestE;
static int curx[N+1];

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (rnd64()>>11)*(1.0/9007199254740992.0); }
static inline int rndn(int n){ return (int)(rnd64()%(unsigned)n); }

void setup(void){
  int tot=0;
  for(int d=1; d<=N; d++){ kd[d]=N/d; off[d]=tot; tot+=kd[d]; }
  ps=malloc(sizeof(int)*tot);
  for(int p=1;p<=N;p++) ndiv[p]=0;
  for(int d=1; d<=N; d++) for(int p=d; p<=N; p+=d) divs[p][ndiv[p]++]=d;
}

void recompute_all(void){
  E=0;
  for(int d=1; d<=N; d++){
    int t=0,o=off[d]; long long f=0;
    for(int m=0;m<kd[d];m++){ t+=x[(m+1)*d]; ps[o+m]=t; f+=(long long)t*t; }
    fd[d]=f; E+=f;
  }
}

static inline long long flip(int p){
  int a=x[p], delta=-2*a; long long dE=0;
  int *dv=divs[p], nd=ndiv[p];
  for(int j=0;j<nd;j++){
    int d=dv[j]; int o=off[d]; int k=kd[d]; int m0=p/d-1;
    long long nf=0;
    int *q=ps+o;
    for(int m=0;m<m0;m++){ long long v=q[m]; nf+=v*v; }
    for(int m=m0;m<k;m++){ int v=q[m]+delta; q[m]=v; nf+=(long long)v*v; }
    dE+=nf-fd[d]; fd[d]=nf;
  }
  x[p]=-a; E+=dE; return dE;
}

void save_best(const char *path){
  FILE *f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static int ord[N];
void local_opt(void){
  int improved=1;
  while(improved){
    improved=0;
    for(int i=0;i<N;i++){ int j=i+rndn(N-i); int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
    for(int i=0;i<N;i++){
      int p=ord[i];
      long long dE=flip(p);
      if(dE<0) improved=1;
      else flip(p);
    }
  }
}

static void perturb(void){
  int type = rndn(100);
  if(type<50){
    int kp=1+rndn(8);
    for(int t=0;t<kp;t++) flip(1+rndn(N));
  } else if(type<75){
    // flip a contiguous block of a random progression
    int d=1+rndn(N); int k=kd[d];
    int m0=rndn(k); int len=1+rndn(k-m0);
    for(int m=m0;m<m0+len;m++) flip((m+1)*d);
  } else if(type<90){
    // contiguous segment of indices
    int p=1+rndn(N); int len=1+rndn(20);
    for(int t=0;t<len && p+t<=N;t++) flip(p+t);
  } else {
    // flip every multiple of a random d in a random residue-ish set: multiples of d with random sign subset
    int d=1+rndn(N); int k=kd[d];
    int cnt=1+rndn(4);
    for(int t=0;t<cnt;t++) flip((1+rndn(k))*d);
  }
}

int main(int argc,char**argv){
  long long seed = argc>1?atoll(argv[1]):12345;
  double tlimit = argc>2?atof(argv[2]):10.0;
  double Tils = argc>3?atof(argv[3]):10.0;
  rs ^= (unsigned long long)seed*0x9E3779B97F4A7C15ULL;
  for(int i=0;i<200;i++) rnd64();
  setup();
  for(int i=1;i<=N;i++) ord[i-1]=i;
  bestE = (long long)1<<62;
  clock_t t0=clock();
  int haveStart=0;
  FILE *f=fopen("/work/best.txt","r");
  if(f){
    char buf[4096]; size_t n=fread(buf,1,4000,f); fclose(f);
    int j=1;
    for(size_t i=0;i<n && j<=N;i++){
      if(buf[i]=='+') x[j++]=1; else if(buf[i]=='-') x[j++]=-1;
    }
    if(j==N+1){ haveStart=1; recompute_all(); memcpy(bestx,x,sizeof(x)); bestE=E;
      fprintf(stderr,"start from file E=%lld\n",E); }
  }
  if(!haveStart){ for(int i=1;i<=N;i++) x[i]=(rnd64()&1)?1:-1; recompute_all(); memcpy(bestx,x,sizeof(x)); bestE=E; }

  long long rounds=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    memcpy(curx,x,sizeof(x));
    long long curE=E;
    perturb();
    local_opt();
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save_best("/work/best.txt"); }
    int acc = (E<=curE) || (rndd() < exp(-(double)(E-curE)/Tils));
    if(!acc){ memcpy(x,curx,sizeof(x)); recompute_all(); }
    rounds++;
    if((rounds & 2047)==0)
      fprintf(stderr,"rounds %lld E=%lld best=%lld t=%.1f\n",rounds,E,bestE,el);
  }
  printf("BEST %lld rounds %lld\n",bestE,rounds);
  return 0;
}
