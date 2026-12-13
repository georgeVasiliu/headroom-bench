#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
#define MAXK 20
static int Q[N+1][N+1];
static int x[N+1];
static long long E;
static int bestx[N+1];
static long long bestE;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int n){return (int)(rnd64()%(unsigned long long)n);}
static inline double rnd01(){return (rnd64()>>11)*(1.0/9007199254740992.0);}
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static long long fullE(){long long e=0;for(int i=1;i<=N;i++)for(int j=1;j<=N;j++)e+=(long long)Q[i][j]*x[i]*x[j];return e;}
static void buildQ(){
  for(int d=1;d<=N;d++){int Md=N/d;
    for(int i=1;i<=Md;i++)for(int j=1;j<=Md;j++){int mx=i>j?i:j;Q[i*d][j*d]+=Md-mx+1;}}
}
static int S[MAXK],xs[MAXK],bestxs[MAXK];
static int w[MAXK][MAXK],cc[MAXK],inS[N+1];
static long long g[MAXK];
static void solve_subset(int k){
  memset(inS,0,sizeof(int)*(N+1));
  for(int a=0;a<k;a++)inS[S[a]]=1;
  for(int a=0;a<k;a++){
    long long h=0;int*Qa=Q[S[a]];
    for(int j=1;j<=N;j++) if(!inS[j]) h+=(long long)Qa[j]*x[j];
    cc[a]=2*(int)h;
    for(int b=0;b<k;b++) w[a][b]=2*Qa[S[b]];
  }
  for(int a=0;a<k;a++)xs[a]=x[S[a]];
  long long cost=0;
  for(int a=0;a<k;a++){
    cost+=(long long)cc[a]*xs[a];
    for(int b=a+1;b<k;b++) cost+=(long long)w[a][b]*xs[a]*xs[b];
  }
  for(int a=0;a<k;a++){long long s=cc[a];for(int b=0;b<k;b++)if(b!=a)s+=(long long)w[a][b]*xs[b];g[a]=s;}
  long long bestcost=cost; memcpy(bestxs,xs,sizeof(int)*k);
  int total=1<<k,prev=0;
  for(int step=1;step<total;step++){
    int gray=step^(step>>1);int diff=gray^prev;int t=__builtin_ctz(diff);prev=gray;
    cost-=2LL*xs[t]*g[t];
    int oldxt=xs[t];
    for(int a=0;a<k;a++) if(a!=t) g[a]-=2LL*w[a][t]*oldxt;
    xs[t]=-oldxt;
    if(cost<bestcost){bestcost=cost;memcpy(bestxs,xs,sizeof(int)*k);}
  }
}
static void apply_move(int k){
  for(int a=0;a<k;a++){
    if(bestxs[a]!=x[S[a]]){
      int i=S[a];
      long long gi=0;int*Qi=Q[i];
      for(int j=1;j<=N;j++) gi+=(long long)Qi[j]*x[j];
      E+=-4LL*x[i]*gi+4LL*Q[i][i];
      x[i]=-x[i];
    }
  }
}
int main(int argc,char**argv){
  const char*sf=argv[1];const char*of=argv[2];double budget=atof(argv[3]);
  int kbase=argc>4?atoi(argv[4]):14;
  int submode=argc>6?atoi(argv[6]):0;
  int kickmax=argc>7?atoi(argv[7]):5;
  if(argc>5)rs^=strtoull(argv[5],0,10)*0x9E3779B97F4A7C15ULL;
  buildQ();
  FILE*f=fopen(sf,"r");int c,k=0;
  while((c=fgetc(f))!=EOF){if(c=='+')x[++k]=1;else if(c=='-')x[++k]=-1;}
  fclose(f);
  E=fullE();bestE=E;memcpy(bestx,x,sizeof(x));
  printf("start E=%lld kbase=%d\n",E,kbase);fflush(stdout);
  double t0=now();long long moves=0,improves=0;int sinceimp=0;long long acc=0;
  while(now()-t0<budget){
    memset(inS,0,sizeof(int)*(N+1));
    int kk=kbase;
    int typ = (submode==3)? rndint(3) : submode;
    if(typ==0){ /* random subset */
      for(int a=0;a<kk;a++){
        int v,tries=0;
        do{v=1+rndint(N);tries++;}while(inS[v]&&tries<200);
        S[a]=v;inS[v]=1;
      }
    } else if(typ==1){ /* contiguous block */
      int st=1+rndint(N-kk+1);
      for(int a=0;a<kk;a++)S[a]=st+a;
    } else { /* multiples of a random d, size<=kk */
      int d=1+rndint(N/2);
      int cnt=N/d; if(cnt>kk)cnt=kk;
      int st=1+rndint((N/d)-cnt+1);
      for(int a=0;a<cnt;a++)S[a]=(st+a)*d;
      kk=cnt;
    }
    solve_subset(kk);
    apply_move(kk);
    moves++;
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));improves++;sinceimp=0;
      FILE*g2=fopen(of,"w");for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',g2);fputc('\n',g2);fclose(g2);
      printf("t=%.1f moves=%lld E=%lld\n",now()-t0,moves,bestE);fflush(stdout);
    } else sinceimp++;
    if(sinceimp>40){
      memcpy(x,bestx,sizeof(x));E=bestE;
      int np=2+rndint(kickmax);
      for(int j=0;j<np;j++){int i=1+rndint(N);long long gi=0;int*Qi=Q[i];for(int jj=1;jj<=N;jj++)gi+=(long long)Qi[jj]*x[jj];E+=-4LL*x[i]*gi+4LL*Q[i][i];x[i]=-x[i];}
      sinceimp=0;
    }
  }
  printf("BEST %lld moves=%lld improves=%lld\n",bestE,moves,improves);
  return 0;
}
