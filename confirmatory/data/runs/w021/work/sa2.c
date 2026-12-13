#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 650
#ifndef KICKAT
#define KICKAT 60000
#endif
#ifndef LNSR
#define LNSR 6
#endif
#ifndef TABSTEP
#define TABSTEP 300
#endif
#ifndef KB
#define KB 13
#endif
static int Q[N][N];
static int x[N], g[N];
static long long E;

static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int irand(int n){ return (int)(rnd()%(unsigned)n); }

static long long energy(){ long long e=0; for(int i=0;i<N;i++){ long long s=0; const int*Qi=Q[i]; for(int j=0;j<N;j++) s+=(long long)Qi[j]*x[j]; e+=s*x[i]; } return e; }
static void setg(){ for(int i=0;i<N;i++){ long long s=0; const int*Qi=Q[i]; for(int j=0;j<N;j++) s+=(long long)Qi[j]*x[j]; g[i]=(int)s; } }

static long long bestE;
static int bestx[N];
static const char* outpath;

static void savebest(){
  FILE*f=fopen(outpath,"w");
  for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

/* exact optimization over block of KB indices: brute force 2^KB */
static int blk[KB];
static void lns(){
  for(int t=0;t<KB;t++){ int r; int ok; do{ r=irand(N); ok=1; for(int u=0;u<t;u++) if(blk[u]==r) ok=0; }while(!ok); blk[t]=r; }
  int h[KB]; long long Qb[KB][KB];
  for(int a=0;a<KB;a++){ int i=blk[a]; long long s=g[i]; for(int b=0;b<KB;b++){ int j=blk[b]; Qb[a][b]=Q[i][j]; s-=(long long)Q[i][j]*x[j]; } h[a]=(int)s; }
  long long bestF=0; int bestmask=0;
  long long cur=0; int curmask=0;
  /* gray code enumeration */
  for(long long m=1;m<(1LL<<KB);m++){
    int b=__builtin_ctzll(m);
    int sgn=-x[blk[b]]; /* new value of block element b: we toggle it */
    /* delta computation: flipping element b in the block */
    /* F = 2 sum h_a y_a + sum_{a,c} Qb y_a y_c ; y_a = current block value */
    /* we maintain y_a as current block values (initially x) */
    /* delta when flipping y_b: 4*h_b*y_b ... careful */
    /* F(y)=2 sum_a h_a y_a + sum_{a,c} Qb[a][c] y_a y_c */
    /* flipping y_b: dF = -4*h_b*y_b -4*y_b*sum_{a!=b} Qb[b][a] y_a  */
    long long yb=x[blk[b]];
    long long sb=0; for(int a=0;a<KB;a++) if(a!=b) sb+=(long long)Qb[b][a]*x[blk[a]];
    cur += -4*h[b]*yb - 4*yb*sb;
    x[blk[b]]=-x[blk[b]];
    if(cur<bestF){ bestF=cur; bestmask=curmask^(1<<b); }
    curmask^=(1<<b);
  }
  /* restore x to original block values */
  for(long long m=1;m<(1LL<<KB);m++){ int b=__builtin_ctzll(m); x[blk[b]]=-x[blk[b]]; }
  /* now apply bestmask */
  if(bestmask){
    for(int a=0;a<KB;a++) if(bestmask>>a&1) x[blk[a]]=-x[blk[a]];
    setg(); E=energy();
  }
}

int main(int argc,char**argv){
  outpath = argc>1?argv[1]:"best2.txt";
  double secs = argc>2?atof(argv[2]):30.0;
  rs = argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
  if(!rs) rs=1;
  const char* startf = argc>4?argv[4]:"";
  int mode = argc>5?atoi(argv[5]):0;
  for(int d=1; d<=N; d++){
    int M=N/d;
    for(int a=1;a<=M;a++){
      int *Qr=&Q[a*d-1][0];
      for(int b=1;b<=M;b++){ int mx = a>b?a:b; Qr[b*d-1] += (M-mx+1); }
    }
  }
  /* init */
  FILE*fs=NULL;
  if(startf[0] && (fs=fopen(startf,"r"))){
    char buf[100000]; int n=0; int c;
    while((c=fgetc(fs))!=EOF && n<N){ if(c=='+') x[n++]=1; else if(c=='-') x[n++]=-1; }
    fclose(fs);
    if(n<N){ fprintf(stderr,"bad start file\n"); return 1; }
  } else {
    for(int i=0;i<N;i++) x[i] = mode==1 ? ((rnd()&1)?1:-1) : ((__builtin_popcount(i)&1)?-1:1);
  }
  setg(); E=energy();
  bestE=E; memcpy(bestx,x,sizeof(x)); savebest();
  printf("init E=%lld\n",E); fflush(stdout);
  int *tabu = calloc(N,sizeof(int));
  long long iter=0;
  long long lastimp=0;
  clock_t t0=clock();
  int tenureBase=10, tenureSpread=12;
  while(1){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > secs) break;
    /* tabu phase: 300 iterations */
    for(int step=0; step<TABSTEP; step++){
      iter++;
      int bestk=-1; int bestd=0;
      for(int k=0;k<N;k++){
        int d = -4*x[k]*g[k] + 4*Q[k][k];
        if(tabu[k]<=iter || E+d<bestE){
          if(bestk<0 || d<bestd || (d==bestd && (rnd()&1))){ bestk=k; bestd=d; }
        }
      }
      if(bestk<0) bestk = irand(N);
      if(bestk<0) break;
      int d = -4*x[bestk]*g[bestk] + 4*Q[bestk][bestk];
      int xk=x[bestk];
      const int*Qk=Q[bestk];
      for(int j=0;j<N;j++) g[j] -= 2*xk*Qk[j];
      x[bestk]=-xk; E += d;
      tabu[bestk] = (int)(iter + tenureBase + irand(tenureSpread));
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(); lastimp=iter;
        if(bestE<=0) break;
      }
    }
    /* lns phase: a few block optimizations */
    for(int r=0;r<LNSR;r++){
      lns();
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(); lastimp=iter; }
    }
    if(iter-lastimp > KICKAT){
      /* restart: from best with kick */
      memcpy(x,bestx,sizeof(x));
      int nf = 4 + irand(12);
      for(int t=0;t<nf;t++){ int k=irand(N); x[k]=-x[k]; }
      setg(); E=energy();
      memset(tabu,0,N*sizeof(int));
      lastimp=iter;
    }
  }
  printf("done bestE=%lld\n",bestE);
  memcpy(x,bestx,sizeof(x)); savebest();
  return 0;
}
