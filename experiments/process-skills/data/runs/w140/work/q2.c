#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 650
static int N;
static int Q[MAXN+1][MAXN+1];
static long long g[MAXN+1];
static int x[MAXN+1];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long energy(){long long e=0;for(int i=1;i<=N;i++)e+=(long long)x[i]*g[i];return e;}
static void initg(){for(int j=1;j<=N;j++){long long s=0;for(int i=1;i<=N;i++)s+=(long long)Q[i][j]*x[i];g[j]=s;}E=energy();}
static inline void flip(int j){ x[j]=-x[j]; for(int i=1;i<=N;i++)g[i]+=2LL*x[j]*Q[i][j]; }
static int quench1(){
  int cnt=0;
  while(1){
    int bj=-1; long long bd=0;
    for(int j=1;j<=N;j++){ long long d=-4LL*x[j]*g[j]+4LL*Q[j][j]; if(d<bd){bd=d;bj=j;} }
    if(bj<0)break; flip(bj); cnt++;
  }
  return cnt;
}
static int quench2(){
  int cnt=0;
  while(1){
    int bj=-1,bk=-1; long long bd=0;
    for(int j=1;j<=N;j++){
      long long dj=-4LL*x[j]*g[j]+4LL*Q[j][j];
      for(int k=j+1;k<=N;k++){
        long long d=dj-4LL*x[k]*g[k]+4LL*Q[k][k]+8LL*x[j]*x[k]*Q[j][k];
        if(d<bd){bd=d;bj=j;bk=k;}
      }
    }
    if(bj<0)break; flip(bj); flip(bk); cnt++;
  }
  return cnt;
}
static void quenchfull(){ while(1){ int a=quench1(); int b=quench2(); if(a==0&&b==0)break; } }
static long long bestE; static int bestx[MAXN+1];
static void save(const char*fn){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void loadx(const char*fn){FILE*fp=fopen(fn,"r");int c,i=1;while((c=fgetc(fp))!=EOF&&i<=N){if(c=='+'){x[i]=1;i++;}else if(c=='-'){x[i]=-1;i++;}}fclose(fp);}
int main(int argc,char**argv){
  FILE*f=fopen("Q.txt","r"); if(fscanf(f,"%d",&N)!=1)return 1;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++)if(fscanf(f,"%d",&Q[i][j])!=1)return 1;
  fclose(f);
  rs=atoll(argv[1]); long long iters=atoll(argv[2]); const char*initf=argv[3];
  loadx(initf); initg(); quenchfull(); bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); save("best_q2.txt");
  fprintf(stderr,"start E=%lld\n",E);
  long long curE=bestE; int curx[MAXN+1]; memcpy(curx,bestx,sizeof(int)*(N+1));
  for(long long it=0;it<iters;it++){
    memcpy(x,curx,sizeof(int)*(N+1)); initg();
    int type=rnd()%10; int k;
    if(type<7){ k=2+rnd()%5; for(int t=0;t<k;t++)x[1+rnd()%N]*=-1; }
    else if(type<9){ // block flip
      int len=2+rnd()%12; int st=1+rnd()%(N-len); for(int t=st;t<st+len;t++)x[t]*=-1; }
    else { k=8+rnd()%20; for(int t=0;t<k;t++)x[1+rnd()%N]*=-1; }
    initg(); quenchfull();
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save("best_q2.txt");fprintf(stderr,"it=%lld NEWBEST %lld\n",it,bestE);}
    if(E<=curE || rndd()<0.02){ curE=E; memcpy(curx,x,sizeof(int)*(N+1)); }
    else if(rndd()<0.1){ curE=bestE; memcpy(curx,bestx,sizeof(int)*(N+1)); }
    if(it%500==0)fprintf(stderr,"it=%lld best=%lld cur=%lld\n",it,bestE,curE);
  }
  fprintf(stderr,"BEST %lld score %lld\n",bestE,(long long)(1000000000LL/bestE));
  return 0;
}
