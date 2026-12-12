#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
#define MAXK 22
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
static void savebest(const char*of){
  bestE=E;memcpy(bestx,x,sizeof(x));
  FILE*g2=fopen(of,"w");for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',g2);fputc('\n',g2);fclose(g2);
}
int main(int argc,char**argv){
  const char*sf=argv[1];const char*of=argv[2];double budget=atof(argv[3]);
  int kbase=argc>4?atoi(argv[4]):18;
  if(argc>5)rs^=strtoull(argv[5],0,10)*0x9E3779B97F4A7C15ULL;
  int kickmax=argc>6?atoi(argv[6]):5;
  int eps100=argc>7?atoi(argv[7]):2;   /* accept local opt if E <= cur*(1+eps) */
  int failslim=argc>8?atoi(argv[8]):30;
  buildQ();
  FILE*f=fopen(sf,"r");int c,k=0;
  while((c=fgetc(f))!=EOF){if(c=='+')x[++k]=1;else if(c=='-')x[++k]=-1;}
  fclose(f);
  E=fullE();bestE=E;memcpy(bestx,x,sizeof(x));
  savebest(of);
  printf("start E=%lld k=%d kick=%d eps=%d\n",E,kbase,kickmax,eps100);fflush(stdout);
  double t0=now();long long moves=0,nloc=0;int fails=0;
  long long curLocal=E;
  while(now()-t0<budget){
    int kk=kbase;
    int typ=argc>9?atoi(argv[9]):0;
    if(typ==0){int st=1+rndint(N-kk+1);for(int a=0;a<kk;a++)S[a]=st+a;}
    else if(typ==1){int h=kk/2;int st1=1+rndint(N-h+1);int st2=1+rndint(N-h+1);
      for(int a=0;a<h;a++){S[a]=st1+a;S[h+a]=st2+a;}kk=2*h;}
    else if(typ>=2&&typ<=9){int stride;
      if(typ==2)stride=2; else if(typ==4)stride=3; else if(typ==5)stride=4;
      else if(typ==6)stride=1+rndint(6); else if(typ==7)stride=1+rndint(3);
      else if(typ==8)stride=1+rndint(10); else if(typ==9){double r=rnd01();stride=r<0.35?1:(r<0.6?2:(r<0.78?3:(r<0.9?4:1+rndint(12))));}
      else stride=2;
      int st=1+rndint(N-stride*(kk-1));
      for(int a=0;a<kk;a++)S[a]=st+stride*a;}
    else if(typ==3){int d=1+rndint(20);int cnt=N/d;if(cnt>kk)cnt=kk;int st=1+rndint((N/d)-cnt+1);for(int a=0;a<cnt;a++)S[a]=(st+a)*d;kk=cnt;}
    else if(typ==10){int h=kk/2;int stride=1+rndint(4);
      for(int tries=0;tries<50;tries++){
        int st1=1+rndint(N-stride*(h-1));int st2=1+rndint(N-stride*(h-1));
        int ok=1;
        for(int a=0;a<h&&ok;a++)for(int b=0;b<h;b++) if(st1+stride*a==st2+stride*b){ok=0;break;}
        if(ok){for(int a=0;a<h;a++){S[a]=st1+stride*a;S[h+a]=st2+stride*a;}kk=2*h;break;}
      }
    }
    else {int st=1+rndint(N-kk+1);for(int a=0;a<kk;a++)S[a]=st+a;}
    solve_subset(kk);
    long long oldE=E;
    apply_move(kk);
    moves++;
    if(E<oldE){fails=0;if(E<bestE){savebest(of);printf("t=%.1f m=%lld E=%lld\n",now()-t0,moves,bestE);fflush(stdout);}}
    else fails++;
    if(fails>=failslim){
      /* local optimum reached at E */
      nloc++; curLocal=E;
      int np=2+rndint(kickmax);
      for(int j=0;j<np;j++){int i=1+rndint(N);long long gi=0;int*Qi=Q[i];for(int jj=1;jj<=N;jj++)gi+=(long long)Qi[jj]*x[jj];E+=-4LL*x[i]*gi+4LL*Q[i][i];x[i]=-x[i];}
      /* decide: keep current (drift) or revert to global best */
      double r=rnd01();
      if(E>bestE*(1.0+eps100/100.0) && r>0.02){ memcpy(x,bestx,sizeof(x)); E=bestE; }
      fails=0;
    }
  }
  printf("BEST %lld moves=%lld locals=%lld\n",bestE,moves,nloc);
  return 0;
}
