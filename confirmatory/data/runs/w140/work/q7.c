#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 650
static int N=650, H=325;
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
static inline long long paird(int i){ int a=2*i-1,b=2*i; return delt(a)+delt(b)+8LL*x[a]*x[b]*Q[a][b]; }
static inline void pairflip(int i){ flip(2*i-1); flip(2*i); }
static void quench1(){ while(1){ int bj=-1; long long bd=0; for(int j=1;j<=N;j++){long long d=delt(j); if(d<bd){bd=d;bj=j;}} if(bj<0)break; flip(bj);} }
static int quench2(){ int cnt=0; while(1){ int bj=-1,bk=-1; long long bd=0;
    for(int j=1;j<=N;j++){ long long dj=delt(j); int*Qj=Q[j]; for(int k=j+1;k<=N;k++){ long long d=dj+delt(k)+8LL*x[j]*x[k]*Qj[k]; if(d<bd){bd=d;bj=j;bk=k;} } }
    if(bj<0)break; flip(bj); flip(bk); cnt++; } return cnt; }
static void quenchfull(){ while(1){ quench1(); if(!quench2())break; } }
static void qpair1(){ while(1){ int bi=-1; long long bd=0; for(int i=1;i<=H;i++){long long d=paird(i); if(d<bd){bd=d;bi=i;}} if(bi<0)break; pairflip(bi);} }
static int qpair2(){ int cnt=0; while(1){ int bi=-1,bj=-1; long long bd=0;
   for(int i=1;i<=H;i++){ long long di=paird(i); int a=2*i-1,b=2*i;
     for(int k=i+1;k<=H;k++){ int c=2*k-1,d2=2*k;
       long long dd=di+paird(k)+8LL*(x[a]*x[c]*Q[a][c]+x[a]*x[d2]*Q[a][d2]+x[b]*x[c]*Q[b][c]+x[b]*x[d2]*Q[b][d2]);
       if(dd<bd){bd=dd;bi=i;bj=k;} } }
   if(bi<0)break; pairflip(bi); pairflip(bj); cnt++; } return cnt; }
static void qpairfull(){ while(1){ qpair1(); if(!qpair2())break; } }
static long long bestE=1LL<<62; static int bestx[MAXN+1];
static void save(const char*fn,const int*v){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(v[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void loadx(const char*fn,int*v){FILE*fp=fopen(fn,"r");int c,i=1;while((c=fgetc(fp))!=EOF&&i<=N){if(c=='+'){v[i]=1;i++;}else if(c=='-'){v[i]=-1;i++;}}fclose(fp);}
int main(int argc,char**argv){
  FILE*f=fopen("Q.txt","r"); if(fscanf(f,"%d",&N)!=1)return 1; H=N/2;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){ if(fscanf(f,"%d",&Q[i][j])!=1)return 1; Qt[j][i]=Q[i][j]; }
  fclose(f);
  rs=atoll(argv[1]); long long iters=atoll(argv[2]);
  // start: random y
  for(int i=1;i<=H;i++){ int y=(rnd()&1)?1:-1; x[2*i-1]=y; x[2*i]=-y; }
  initg(); qpairfull();
  // unrestricted quench to get true energy
  { int tmp[MAXN+1]; memcpy(tmp,x,sizeof tmp); quenchfull(); if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save("best_q7.txt",x);} memcpy(x,tmp,sizeof tmp); initg(); }
  fprintf(stderr,"restricted local opt E=%lld\n",E);
  int curx[MAXN+1]; long long curE=E; memcpy(curx,x,sizeof(int)*(N+1));
  for(long long it=0;it<iters;it++){
    memcpy(x,curx,sizeof(int)*(N+1)); initg();
    int k=1+rnd()%4; for(int t=0;t<k;t++)pairflip(1+rnd()%H);
    initg(); qpairfull();
    if(E<curE){curE=E;memcpy(curx,x,sizeof(int)*(N+1));}
    else if(rndd()<0.2){curE=bestE<curE?bestE:curE;}
    // evaluate true energy after unrestricted quench (cheap: from a pair-local-opt it is near a full local opt)
    if(it%5==0||E<curE+4){
      int tmp[MAXN+1]; memcpy(tmp,x,sizeof tmp); long long ce=E;
      quenchfull();
      if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save("best_q7.txt",x);fprintf(stderr,"it=%lld NEWBEST %lld (restricted %lld)\n",it,bestE,ce);}
      memcpy(x,tmp,sizeof tmp); initg();
    }
  }
  fprintf(stderr,"BEST %lld score %lld\n",bestE,(long long)(1000000000LL/bestE));
  return 0;
}
