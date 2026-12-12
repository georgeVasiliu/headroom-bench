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
static int quench3(){ int bj=-1,bk=-1,bl=-1; long long bd=0;
  for(int j=1;j<=N;j++){ long long dj=delt(j); int xj=x[j]; int*Qj=Q[j];
    for(int k=j+1;k<=N;k++){ long long djk=dj+delt(k)+8LL*xj*x[k]*Qj[k]; int xk=x[k]; int*Qk=Q[k];
      for(int l=k+1;l<=N;l++){ long long d=djk+delt(l)+8LL*(xj*x[l]*Qj[l]+xk*x[l]*Qk[l]); if(d<bd){bd=d;bj=j;bk=k;bl=l;} } } }
  if(bj<0)return 0; flip(bj);flip(bk);flip(bl);return 1; }
static long long bestE=1LL<<62; static int bestx[MAXN+1];
static void save(const char*fn,const int*v){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(v[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void loadx(const char*fn,int*v){FILE*fp=fopen(fn,"r");int c,i=1;while((c=fgetc(fp))!=EOF&&i<=N){if(c=='+'){v[i]=1;i++;}else if(c=='-'){v[i]=-1;i++;}}fclose(fp);}
#define POOL 40
static int pool[POOL][MAXN+1]; static long long poolE[POOL]; static int npool=0;
static void addpool(long long e,int*v){
  if(npool<POOL){ memcpy(pool[npool],v,sizeof(int)*(N+1)); poolE[npool]=e; npool++; return; }
  int w=0; for(int i=1;i<npool;i++) if(poolE[i]>poolE[w]) w=i;
  if(e<poolE[w]){ memcpy(pool[w],v,sizeof(int)*(N+1)); poolE[w]=e; }
}
int main(int argc,char**argv){
  FILE*f=fopen("Q.txt","r"); if(fscanf(f,"%d",&N)!=1)return 1;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){ if(fscanf(f,"%d",&Q[i][j])!=1)return 1; Qt[j][i]=Q[i][j]; }
  fclose(f);
  rs=atoll(argv[1]); long long iters=atoll(argv[2]);
  for(int a=3;a<argc;a++){ loadx(argv[a],x); initg(); quenchfull(); addpool(E,x);
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save("best_q6.txt",x);} }
  fprintf(stderr,"pool %d best %lld\n",npool,bestE);
  for(long long it=0;it<iters;it++){
    int a=rnd()%npool, b=rnd()%npool;
    if(a==b) b=(b+1)%npool;
    // crossover: common part kept, differing part random; then kick
    for(int i=1;i<=N;i++){
      if(pool[a][i]==pool[b][i]) x[i]=pool[a][i];
      else x[i]=(rnd()&1)?pool[a][i]:pool[b][i];
    }
    int nk=rnd()%4; for(int t=0;t<nk;t++)x[1+rnd()%N]*=-1;
    initg(); quenchfull();
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save("best_q6.txt",x);fprintf(stderr,"it=%lld NEWBEST %lld\n",it,bestE);}
    addpool(E,x);
  }
  // final: ILS on best + 3flip
  memcpy(x,bestx,sizeof(int)*(N+1)); initg();
  int curx[MAXN+1]; long long curE=E; memcpy(curx,x,sizeof(int)*(N+1));
  for(long long it=0;it<iters;it++){
    memcpy(x,curx,sizeof(int)*(N+1)); initg();
    int k=2+rnd()%4; for(int t=0;t<k;t++)x[1+rnd()%N]*=-1;
    initg(); quenchfull();
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save("best_q6.txt",x);fprintf(stderr,"ILS it=%lld NEWBEST %lld\n",it,bestE);}
    if(E<=curE+2){curE=E;memcpy(curx,x,sizeof(int)*(N+1));}
    else if(rndd()<0.2){curE=bestE;memcpy(curx,bestx,sizeof(int)*(N+1));}
  }
  memcpy(x,bestx,sizeof(int)*(N+1)); initg();
  for(int r=0;r<15;r++){ if(!quench3())break; quenchfull();
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save("best_q6.txt",x);fprintf(stderr,"3flip NEWBEST %lld\n",bestE);} }
  fprintf(stderr,"BEST %lld score %lld\n",bestE,(long long)(1000000000LL/bestE));
  return 0;
}
