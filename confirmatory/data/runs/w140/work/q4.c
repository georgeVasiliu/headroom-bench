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
static long long delt(int j){return -4LL*x[j]*g[j]+4LL*Q[j][j];}
static void quench1(){ while(1){ int bj=-1; long long bd=0; for(int j=1;j<=N;j++){long long d=delt(j); if(d<bd){bd=d;bj=j;}} if(bj<0)break; flip(bj);} }
static int quench2(){ int cnt=0; while(1){ int bj=-1,bk=-1; long long bd=0;
    for(int j=1;j<=N;j++){ long long dj=delt(j); for(int k=j+1;k<=N;k++){ long long d=dj+delt(k)+8LL*x[j]*x[k]*Q[j][k]; if(d<bd){bd=d;bj=j;bk=k;} } }
    if(bj<0)break; flip(bj); flip(bk); cnt++; } return cnt; }
static void quenchfull(){ while(1){ quench1(); if(!quench2())break; } }
static long long bestE; static int bestx[MAXN+1];
static void save(const char*fn){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void loadx(const char*fn){FILE*fp=fopen(fn,"r");int c,i=1;while((c=fgetc(fp))!=EOF&&i<=N){if(c=='+'){x[i]=1;i++;}else if(c=='-'){x[i]=-1;i++;}}fclose(fp);}
static void consider(){ E=energy(); if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save("best_q4.txt");fprintf(stderr,"NEWBEST %lld\n",bestE);} }
int main(int argc,char**argv){
  FILE*f=fopen("Q.txt","r"); if(fscanf(f,"%d",&N)!=1)return 1;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++)if(fscanf(f,"%d",&Q[i][j])!=1)return 1;
  fclose(f);
  rs=atoll(argv[1]); const char*mode=argv[2];
  bestE=1LL<<62;
  if(mode[0]=='A'){ int starts=atoi(argv[3]);
    int hist[100]; memset(hist,0,sizeof hist);
    for(int s=0;s<starts;s++){ for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1; initg(); quenchfull(); consider();
      int b=0; long long v=E; while(v>1){v>>=1;b++;} if(b<100)hist[b]++; }
    for(int i=0;i<100;i++)if(hist[i])fprintf(stderr,"E in [2^%d,2^%d): %d\n",i,i+1,hist[i]);
  } else {
    double T0=atof(argv[3]),T1=atof(argv[4]); long long iters=atoll(argv[5]);
    if(argc>6) loadx(argv[6]); else for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;
    initg(); quenchfull(); consider();
    fprintf(stderr,"start %lld\n",E);
    for(long long it=0;it<iters;it++){
      double T=T0*pow(T1/T0,(double)it/(double)iters);
      int j=1+rnd()%N; long long d=delt(j);
      if(d<=0||rndd()<exp(-(double)d/T)) flip(j);
      if(it%2000000==0){ quench1(); consider(); }
    }
    quenchfull(); consider();
  }
  fprintf(stderr,"BEST %lld score %lld\n",bestE,(long long)(1000000000LL/bestE));
  return 0;
}
