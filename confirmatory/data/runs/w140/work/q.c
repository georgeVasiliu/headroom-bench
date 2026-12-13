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
static int quench1(){ // returns number of flips
  int cnt=0;
  while(1){
    int bj=-1; long long bd=0;
    for(int j=1;j<=N;j++){ long long d=-4LL*x[j]*g[j]+4LL*Q[j][j]; if(d<bd){bd=d;bj=j;} }
    if(bj<0)break; flip(bj); cnt++;
  }
  return cnt;
}
static int quench2(){ // best improving pair move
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
static void consider(){
  E=energy();
  if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save("best_q.txt");}
}
int main(int argc,char**argv){
  FILE*f=fopen("Q.txt","r"); fscanf(f,"%d",&N);
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++)fscanf(f,"%d",&Q[i][j]);
  fclose(f);
  rs=atoll(argv[1]); long long iters=atoll(argv[2]);
  int startmode=atoi(argv[3]); // 0 random,1 from file argv[4]
  char*initf=argc>4?argv[4]:NULL;
  bestE=1LL<<62;
  for(long long it=0;it<iters;it++){
    if(startmode==1&&it==0&&initf){
      FILE*fp=fopen(initf,"r"); int c; int i=1; while((c=fgetc(fp))!=EOF&&i<=N){ if(c=='+'){x[i]=1;i++;} else if(c=='-'){x[i]=-1;i++;} } fclose(fp);
    } else if(it==0){ for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1; }
    else { memcpy(x,bestx,sizeof(int)*(N+1)); int k=2+rnd()%4; for(int t=0;t<k;t++)x[1+rnd()%N]*=-1; }
    initg();
    quenchfull();
    consider();
    if(it%50==0)fprintf(stderr,"it=%lld bestE=%lld\n",it,bestE);
  }
  fprintf(stderr,"BEST %lld score %lld\n",bestE,(long long)(1000000000LL/bestE));
  return 0;
}
