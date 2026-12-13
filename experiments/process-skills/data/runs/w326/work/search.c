#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650

static int x[N+1];
static long long Ax[N+1];
static int Ld[N+1];
static int divs[N+1][24];
static int ndivs[N+1];
static long long Ajj[N+1];
static int bestx[N+1];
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
  for(int i=1;i<=N;i++) Ax[i]=0;
  static long long P[N+2], Q[N+2];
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
}

static inline long long deltaFlip(int j){
  return -4LL*x[j]*Ax[j] + 4LL*Ajj[j];
}

static inline void applyFlip(int j){
  curE += deltaFlip(j);
  int c = -2*x[j];
  for(int di=0; di<ndivs[j]; di++){
    int d=divs[j][di];
    int L=Ld[d];
    int jd=j/d;
    for(int m=1;m<=L;m++){
      int a = L+1 - (m>jd? m: jd);
      Ax[d*m] += (long long)c*a;
    }
  }
  x[j] = -x[j];
}

/* steepest descent with best-improvement; ties broken randomly */
static void steepest(){
  for(;;){
    long long bd=0; int bj=-1; int cnt=0;
    for(int j=1;j<=N;j++){
      long long dl=deltaFlip(j);
      if(dl<bd){ bd=dl; bj=j; cnt=1; }
      else if(dl==bd && dl<0){ cnt++; if(xr()%(unsigned)cnt==0) bj=j; }
    }
    if(bj<0) break;
    applyFlip(bj);
  }
}

static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  for(int d=1; d<=N; d++) Ld[d]=N/d;
  for(int i=1; i<=N; i++) ndivs[i]=0;
  for(int d=1; d<=N; d++) for(int m=1; m*d<=N; m++) divs[m*d][ndivs[m*d]++]=d;
  for(int j=1;j<=N;j++){
    long long a=0;
    for(int di=0;di<ndivs[j];di++){ int d=divs[j][di]; a += (long long)(Ld[d]+1-j/d); }
    Ajj[j]=a;
  }
  unsigned long long seed = argc>1? strtoull(argv[1],0,10) : 1;
  rngstate ^= seed*2654435761ULL+0x9E3779B97F4A7C15ULL;
  for(int i=0;i<10;i++) xr();
  double timebudget = argc>2? atof(argv[2]) : 10.0;
  const char* out = argc>3? argv[3] : "/work/best.txt";
  int startmode = argc>4? atoi(argv[4]) : 0; /* 0 alt,1 random,2 file */

  bestE = -1;
  clock_t t0=clock();

  if(startmode==2){
    FILE*f=fopen("/work/best.txt","r");
    char buf[4096]; int n=0;
    while(fgets(buf,sizeof buf,f)){ for(char*p=buf;*p;p++) if(*p=='+'||*p=='-'){ x[++n]= (*p=='+')?1:-1; } }
    fclose(f);
  } else if(startmode==1){
    for(int i=1;i<=N;i++) x[i]= (xr()&1)?1:-1;
  } else {
    for(int i=1;i<=N;i++) x[i]= (i%2)?1:-1;
  }
  computeAx();
  steepest();
  bestE=curE; memcpy(bestx,x,sizeof(x));
  saveBest(out);
  fprintf(stderr,"start E=%lld\n",bestE);

  long long iters=0;
  int stall=0;
  while(1){
    iters++;
    if((iters&7)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>timebudget) break;
    }
    /* perturb best */
    memcpy(x,bestx,sizeof(x));
    computeAx();
    int k = 2 + (int)(xr()%10);
    for(int t=0;t<k;t++){ int j=1+(int)(xr()%N); applyFlip(j); }
    steepest();
    if(curE<bestE){
      bestE=curE; memcpy(bestx,x,sizeof(x)); saveBest(out); stall=0;
      fprintf(stderr,"it %lld E=%lld\n",iters,bestE);
    } else stall++;
    if(stall>2000){ /* random restart */
      stall=0;
      for(int i=1;i<=N;i++) x[i]= (xr()&1)?1:-1;
      computeAx(); steepest();
      if(curE<bestE){ bestE=curE; memcpy(bestx,x,sizeof(x)); saveBest(out); fprintf(stderr,"restart E=%lld\n",bestE); }
    }
  }
  fprintf(stderr,"done iters=%lld bestE=%lld brute=%lld\n",iters,bestE,bruteE());
  saveBest(out);
  printf("%lld\n",bestE);
  return 0;
}
