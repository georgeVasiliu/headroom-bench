#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <limits.h>

#define MAXN 700
#define MAXDIV 40

static int n=650;
static int M[MAXN+1];
static int ndiv[MAXN+1];
static int dv[MAXN+1][MAXDIV];
static int x[MAXN+1];
static double G[MAXN+1];
static double Akk[MAXN+1];
static int act[MAXN+1];      /* which d are included */

static unsigned long long rngstate;
static inline unsigned long long xrand(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline double urand(void){ return (double)(xrand()>>11)*(1.0/9007199254740992.0);}

static long long energy(void){
  long long E=0;
  for(int d=1;d<=n;d++){ if(!act[d]) continue; long long t=0; int m=M[d];
    for(int i=1;i<=m;i++){ t+=x[i*d]; E+=t*t; } }
  return E;
}

static void build(void){
  for(int k=1;k<=n;k++) G[k]=0.0;
  static int buf[MAXN+2];
  for(int d=1;d<=n;d++){ if(!act[d]) continue;
    int m=M[d]; int t=0;
    for(int i=1;i<=m;i++){ t+=x[i*d]; buf[i]=t; }
    double run=0.0;
    for(int i=m;i>=1;i--){ run+=(double)buf[i]; G[i*d]+=run; }
  }
}

static inline double tryflip(int k){ return -4.0*x[k]*G[k] + 4.0*Akk[k]; }

static inline void doflip(int k){
  int xo=x[k]; x[k]=-xo;
  double c=-2.0*(double)xo;
  int *dl=dv[k]; int nd=ndiv[k];
  for(int a=0;a<nd;a++){
    int d=dl[a]; if(!act[d]) continue;
    int i0=k/d; int m=M[d];
    double base=(double)(m-i0+1)*c;
    for(int j=d;j<=n;j+=d){
      int i=j/d;
      if(i<=i0) G[j]+=base; else G[j]+=(double)(m-i+1)*c;
    }
  }
}

static int sweep(int *order){
  int improved=0;
  for(int a=0;a<n;a++){
    int k=order[a];
    double dE=tryflip(k);
    if(dE<0.0){ doflip(k); improved=1; }
  }
  return improved;
}
static void descend_rand(void){
  static int order[MAXN+1]; for(int i=1;i<=n;i++) order[i-1]=i;
  for(;;){
    for(int i=n-1;i>0;i--){int j=(int)(urand()*(i+1)); int t=order[i];order[i]=order[j];order[j]=t;}
    if(!sweep(order)) break;
  }
}

static long long bestE;
static int bestx[MAXN+1];
static char bestfile[256]="best.txt";

static void savebest(long long E){
  if(E>=bestE) return;
  bestE=E;
  memcpy(bestx,x,sizeof(x));
  FILE *f=fopen(bestfile,"w");
  for(int i=1;i<=n;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static void readbest(void){
  bestE=LLONG_MAX;
  FILE *f=fopen(bestfile,"r");
  if(!f) return;
  int i=1,c;
  while((c=fgetc(f))!=EOF){
    if(c=='+') x[i++]=1; else if(c=='-') x[i++]=-1;
    if(i>n) break;
  }
  fclose(f);
  if(i>n){ bestE=energy(); memcpy(bestx,x,sizeof(x)); }
}

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
  n = argc>1?atoi(argv[1]):650;
  unsigned long long seed=argc>2?strtoull(argv[2],0,10):12345;
  double tlimit=argc>3?atof(argv[3]):10.0;
  double T0=argc>4?atof(argv[4]):300.0;
  double T1=argc>5?atof(argv[5]):0.5;
  double frac = argc>6?atof(argv[6]):0.0;
  double itersMul = argc>8?atof(argv[8]):20.0;   /* if >0: only d<=frac*n active (lower bound mode) */
  int dmax = (int)(frac*n);
  if(frac<=0.0 || dmax>n) dmax=n;
  if(argc>7) snprintf(bestfile,sizeof(bestfile),"%s",argv[7]);
  for(int d=1;d<=n;d++){ act[d]=(d<=dmax); M[d]=n/d; }
  for(int d=1;d<=n;d++){
    for(int j=d;j<=n;j+=d){ if(ndiv[j]<MAXDIV) dv[j][ndiv[j]++]=d; if(act[d]) Akk[j]+=(double)(M[d]-j/d+1); }
  }
  rngstate=seed*2654435761ULL+88172645463325252ULL;
  if(!rngstate) rngstate=1;
  readbest();
  double tstart=now();
  long long globest=bestE;
  int restarts=0;
  while(now()-tstart<tlimit){
    restarts++;
    if(restarts%3==0 && bestE<LLONG_MAX){
      /* perturb best */
      memcpy(x,bestx,sizeof(x));
      int kk=1+(int)(urand()*(n/8));
      for(int t=0;t<kk;t++) x[1+(int)(urand()*n)]*=-1;
    } else {
      for(int i=1;i<=n;i++) x[i]= (urand()<0.5)?-1:1;
    }
    build();
    double T=T0;
    long long iters=(long long)(itersMul*n);
    double cool=pow(T1/T0,1.0/(double)iters);
    for(long long it=0; it<iters; it++){
      int k=1+(int)(urand()*n);
      double dE=tryflip(k);
      if(dE<=0.0 || urand()<exp(-dE/T)) doflip(k);
      T*=cool;
    }
    descend_rand();
    long long E=energy();
    if(E<globest){ globest=E; }
    savebest(E);
  }
  fprintf(stderr,"n=%d dmax=%d restarts=%d bestE=%lld\n",n,dmax,restarts,bestE);
  printf("%lld\n",bestE);
  return 0;
}
