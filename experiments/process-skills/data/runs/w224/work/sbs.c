#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define MAXL 18

static int a[N+MAXL+4];      /* 1..N */
static int C[N+2];
static long long E;
static unsigned long long st=88172645463325252ULL;
static inline unsigned long long rnd64(void){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline int rndint(int m){ return (int)(rnd64()%(unsigned)m); }
static double rndd(void){ return (rnd64()>>11)*(1.0/9007199254740992.0); }

static int L;
static long long bestLeafE;
static int bestMask;
static int leafCount;

static int Ld;
static void dfs(int m,int d,long long curE,int mask,int *Cc){
  if(d==Ld){
    if(curE<bestLeafE || (curE==bestLeafE && (rnd64()&1))){
      bestLeafE=curE; bestMask=mask; leafCount++;
    }
    return;
  }
  for(int b=-1;b<=1;b+=2){
    /* append b at position m+1 ; Cc[1..m] valid */
    long long G=0;
    for(int k=1;k<=m;k++) G+= (long long)Cc[k]*a[m+1-k];
    long long nE = curE + 2*b*G + m;
    int tmp[N+MAXL+4];
    memcpy(tmp,Cc,sizeof(int)*(m+2));
    for(int k=1;k<=m;k++) tmp[k]=Cc[k]+b*a[m+1-k];
    a[m+1]=b;
    dfs(m+1,d+1,nE,mask*2+(b>0),tmp);
  }
  a[m+1]=1;
}

static double nowsec(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static long long energy(const int*aa,int n){ long long e=0; for(int k=1;k<n;k++){ long long s=0; for(int i=1;i+k<=n;i++) s+=(long long)aa[i]*aa[i+k]; e+=s*s;} return e; }

int main(int argc,char**argv){
  L=(argc>1)?atoi(argv[1]):12;
  double tlim=(argc>2)?atof(argv[2]):5.0;
  if(argc>3) st=strtoull(argv[3],0,10)*6364136223846793005ULL+1;
  double t0=nowsec();
  long long bestE=1LL<<62; int bestA[N+2];
  int runs=0;
  while(nowsec()-t0<tlim){
    runs++;
    a[1]=1; for(int k=1;k<=N;k++) C[k]=0; E=0;
    int m=1;
    while(m<N){
      bestLeafE=1LL<<62; bestMask=0;
      Ld = (N-m<L)? (N-m) : L;
      int tmp[N+MAXL+4]; memcpy(tmp,C,sizeof(int)*(m+2));
      dfs(m,0,E,0,tmp);
      /* commit first bit of best path */
      int shift=Ld-1;
      int b = ((bestMask>>shift)&1)? 1:-1;
      long long G=0; for(int k=1;k<=m;k++) G+=(long long)C[k]*a[m+1-k];
      E = E + 2*b*G + m;
      for(int k=1;k<=m;k++) C[k]=C[k]+b*a[m+1-k];
      a[m+1]=b; m++;
    }
    long long e=energy(a,N);
    if(e<bestE){ bestE=e; memcpy(bestA,a,sizeof(int)*(N+1));
      FILE*f=fopen("/work/sbs_best.txt","w"); for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
      printf("run %d E=%lld score=%lld\n",runs,bestE,15842000000LL/bestE); fflush(stdout);
    }
  }
  fprintf(stderr,"L=%d runs=%d bestE=%lld\n",L,runs,bestE);
  return 0;
}
