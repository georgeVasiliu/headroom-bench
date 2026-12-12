#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 1200
#define MAXD 64

static int N;
static int x[MAXN+1];
static long long Ax[MAXN+1];
static int Ld[MAXN+1];
static int divs[MAXN+1][MAXD];
static int ndivs[MAXN+1];
static long long Ajj[MAXN+1];
static long long delta[MAXN+1];
static int bestx[MAXN+1];
static int curbestx[MAXN+1];
static long long bestE;
static long long curE;
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline double urand(){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static long long bruteE(){
  long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; E+=t*t; } }
  return E;
}

static void computeAx(){
  static long long P[MAXN+2], Q[MAXN+2];
  for(int i=1;i<=N;i++) Ax[i]=0;
  for(int d=1; d<=N; d++){
    int L=Ld[d];
    long long s=0;
    for(int k=1;k<=L;k++){ s+=x[k*d]; P[k]=s; }
    long long q=0; Q[L+1]=0;
    for(int k=L;k>=1;k--){ q += (long long)(L+1-k)*x[k*d]; Q[k]=q; }
    for(int k=1;k<=L;k++) Ax[k*d] += (long long)(L+1-k)*P[k] + Q[k+1];
  }
  long long E=0;
  for(int i=1;i<=N;i++) E += (long long)x[i]*Ax[i];
  curE=E;
  for(int j=1;j<=N;j++) delta[j] = -4LL*x[j]*Ax[j] + 4LL*Ajj[j];
}

static inline void applyFlip(int j){
  int c = -2*x[j];
  int xjnew = -x[j];
  for(int di=0; di<ndivs[j]; di++){
    int d=divs[j][di];
    int L=Ld[d];
    int jd=j/d;
    for(int m=1;m<=L;m++){
      int k=d*m;
      int a = L+1 - (m>jd? m: jd);
      Ax[k] += (long long)c*a;
      if(k!=j) delta[k] -= 8LL*xjnew*x[k]*a;
    }
  }
  x[j] = xjnew;
  curE += delta[j];
  delta[j] = -4LL*x[j]*Ax[j] + 4LL*Ajj[j];
}

static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static double tstart;
static double elapsed(){ return (double)(clock()-tstart)/CLOCKS_PER_SEC; }

/* full greedy descent: flip any improving move until local min */
static void descend(){
  int improved=1;
  while(improved){
    improved=0;
    for(int j=1;j<=N;j++){
      if(delta[j]<0){ applyFlip(j); improved=1; }
    }
  }
}

int main(int argc,char**argv){
  N = argc>1? atoi(argv[1]) : 650;
  unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 1;
  double timebudget = argc>3? atof(argv[3]) : 10.0;
  const char* out = argc>4? argv[4] : "/work/i.txt";
  const char* inp = argc>5? argv[5] : NULL;
  double T0 = argc>6? atof(argv[6]) : 100.0;
  double T1 = argc>7? atof(argv[7]) : 0.4;
  int mode = argc>8? atoi(argv[8]) : 0; /* 0 SA cycles, 1 threshold ILS */
  int maxk = argc>9? atoi(argv[9]) : 150;
  rngstate ^= seed*2654435761ULL+0x9E3779B97F4A7C15ULL;
  for(int i=0;i<10;i++) xr();

  for(int d=1; d<=N; d++) Ld[d]=N/d;
  for(int i=1; i<=N; i++) ndivs[i]=0;
  for(int d=1; d<=N; d++) for(int m=1; m*d<=N; m++) divs[m*d][ndivs[m*d]++]=d;
  for(int j=1;j<=N;j++){
    long long a=0;
    for(int di=0;di<ndivs[j];di++){ int d=divs[j][di]; a += (long long)(Ld[d]+1-j/d); }
    Ajj[j]=a;
  }
  tstart=clock();

  int got=0;
  if(inp){
    FILE*f=fopen(inp,"r");
    if(f){ char buf[8192]; int n=0;
      while(fgets(buf,sizeof buf,f)){ for(char*p=buf;*p;p++) if(*p=='+'||*p=='-'){ x[++n]= (*p=='+')?1:-1; } }
      fclose(f); got = (n==N);
    }
  }
  if(!got){ for(int i=1;i<=N;i++) x[i]= (xr()&1)?1:-1; }
  computeAx();
  descend();
  bestE=curE; memcpy(bestx,x,sizeof(int)*(N+1));
  saveBest(out);
  fprintf(stderr,"init E=%lld\n",bestE);

  long long flips=0;
  while(elapsed()<timebudget){
    if(mode==0){
      /* SA cycle starting from best */
      memcpy(x,bestx,sizeof(int)*(N+1));
      computeAx();
      double T=T0;
      double ratio = T1/T0;
      long long cyc = (long long)(2.0e6);
      double dec = pow(ratio, 1.0/(double)cyc);
      for(long long s=0;s<cyc;s++){
        int j=1+(int)(xr()%N);
        long long dl=delta[j];
        if(dl<=0 || urand() < exp(-(double)dl/T)) applyFlip(j);
        T*=dec;
        flips++;
        if((s&65535)==65535 && elapsed()>timebudget){ break; }
      }
      descend();
      if(curE<bestE){ bestE=curE; memcpy(bestx,x,sizeof(int)*(N+1)); saveBest(out); fprintf(stderr,"E=%lld T0=%g\n",bestE,T0); }
    } else {
      /* threshold ILS: perturb best strongly, descend, accept if not much worse */
      memcpy(x,bestx,sizeof(int)*(N+1));
      computeAx();
      int k = 20 + (int)(xr()%(unsigned)maxk);
      for(int t=0;t<k;t++){ int j=1+(int)(xr()%N); applyFlip(j); }
      descend();
      if(curE<bestE){ bestE=curE; memcpy(bestx,x,sizeof(int)*(N+1)); saveBest(out); fprintf(stderr,"E=%lld k=%d\n",bestE,k); }
      flips+=k;
    }
  }
  fprintf(stderr,"done bestE=%lld brute=%lld\n",bestE,bruteE());
  saveBest(out);
  printf("%lld\n",bestE);
  return 0;
}
