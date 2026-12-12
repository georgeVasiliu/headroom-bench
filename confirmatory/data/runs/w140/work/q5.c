#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 650
static int N;
static int Q[MAXN+1][MAXN+1], Qt[MAXN+1][MAXN+1];
static long long g[MAXN+1];
static int x[MAXN+1];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long energy(){long long e=0;for(int i=1;i<=N;i++)e+=(long long)x[i]*g[i];return e;}
static void initg(){for(int j=1;j<=N;j++){long long s=0;for(int i=1;i<=N;i++)s+=(long long)Qt[j][i]*x[i];g[j]=s;}E=energy();}
static inline void flip(int j){ x[j]=-x[j]; int*xj=Qt[j]; long long c=2LL*x[j]; for(int i=1;i<=N;i++)g[i]+=c*xj[i]; }
static long long delt(int j){return -4LL*x[j]*g[j]+4LL*Q[j][j];}
static void quench1(){ while(1){ int bj=-1; long long bd=0; for(int j=1;j<=N;j++){long long d=delt(j); if(d<bd){bd=d;bj=j;}} if(bj<0)break; flip(bj);} }
static int quench2(){ int cnt=0; while(1){ int bj=-1,bk=-1; long long bd=0;
    for(int j=1;j<=N;j++){ long long dj=delt(j); int*Qj=Q[j]; for(int k=j+1;k<=N;k++){ long long d=dj+delt(k)+8LL*x[j]*x[k]*Qj[k]; if(d<bd){bd=d;bj=j;bk=k;} } }
    if(bj<0)break; flip(bj); flip(bk); cnt++; } return cnt; }
static void quenchfull(){ while(1){ quench1(); if(!quench2())break; } }
static long long bestE; static int bestx[MAXN+1]; static const char*outf="best_q5.txt";
static void save(const char*fn){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void loadx(const char*fn){FILE*fp=fopen(fn,"r");int c,i=1;while((c=fgetc(fp))!=EOF&&i<=N){if(c=='+'){x[i]=1;i++;}else if(c=='-'){x[i]=-1;i++;}}fclose(fp);}
static void consider(){ E=energy(); if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save(outf);fprintf(stderr,"NEWBEST %lld\n",bestE);} }
int main(int argc,char**argv){
  FILE*f=fopen("Q.txt","r"); if(fscanf(f,"%d",&N)!=1)return 1;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){ if(fscanf(f,"%d",&Q[i][j])!=1)return 1; Qt[j][i]=Q[i][j]; }
  fclose(f);
  rs=atoll(argv[1]); const char*mode=argv[2]; bestE=1LL<<62; if(argc>5) outf=argv[5];
  if(mode[0]=='S'){
    double T0=atof(argv[3]),T1=atof(argv[4]); long long iters=atoll(argv[5]);
    loadx(argv[6]); initg(); quenchfull(); consider(); fprintf(stderr,"start %lld\n",E);
    int curx[MAXN+1]; memcpy(curx,x,sizeof(int)*(N+1));
    for(long long it=0;it<iters;it++){
      double T=T0*pow(T1/T0,(double)it/(double)iters);
      int j=1+rnd()%N; long long d=delt(j);
      if(d<=0||rndd()<exp(-(double)d/T)) flip(j);
      if(it%1000000==0){ quench1(); consider(); memcpy(curx,x,sizeof(int)*(N+1)); }
    }
    quenchfull(); consider();
  } else {
    long long iters=atoll(argv[3]); loadx(argv[4]); initg(); quenchfull(); consider();
    fprintf(stderr,"start %lld\n",E);
    int curx[MAXN+1]; long long curE=E; memcpy(curx,x,sizeof(int)*(N+1));
    for(long long it=0;it<iters;it++){
      memcpy(x,curx,sizeof(int)*(N+1)); initg();
      int type=rnd()%10, k;
      if(type<5){ k=2+rnd()%4; for(int t=0;t<k;t++)x[1+rnd()%N]*=-1; }
      else if(type<8){ k=6+rnd()%10; for(int t=0;t<k;t++)x[1+rnd()%N]*=-1; }
      else { int len=2+rnd()%20; int st=1+rnd()%(N-len); for(int t=st;t<st+len;t++)x[t]*=-1; }
      initg(); quenchfull(); consider();
      if(E<=curE+2){ curE=E; memcpy(curx,x,sizeof(int)*(N+1)); }
      else if(rndd()<0.2){ curE=bestE; memcpy(curx,bestx,sizeof(int)*(N+1)); }
      if(it%1000==0)fprintf(stderr,"it=%lld best=%lld cur=%lld\n",it,bestE,curE);
    }
  }
  fprintf(stderr,"BEST %lld score %lld\n",bestE,(long long)(1000000000LL/bestE));
  return 0;
}
