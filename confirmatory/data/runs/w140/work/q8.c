#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 650
static int N=650;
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
static long long bestE=1LL<<62; static int bestx[MAXN+1];
static void save(const char*fn,const int*v){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(v[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void loadx(const char*fn,int*v){FILE*fp=fopen(fn,"r");int c,i=1;while((c=fgetc(fp))!=EOF&&i<=N){if(c=='+'){v[i]=1;i++;}else if(c=='-'){v[i]=-1;i++;}}fclose(fp);}
int main(int argc,char**argv){
  FILE*f=fopen("Q.txt","r"); if(fscanf(f,"%d",&N)!=1)return 1;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){ if(fscanf(f,"%d",&Q[i][j])!=1)return 1; Qt[j][i]=Q[i][j]; }
  fclose(f);
  rs=atoll(argv[1]); long long steps=atoll(argv[2]);
  if(argc>3) loadx(argv[3],x); else for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;
  initg(); quenchfull(); bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); save("best_q8.txt",x);
  fprintf(stderr,"start %lld\n",bestE);
  static long long tabu[MAXN+1];
  long long stagn=0;
  for(long long s=1;s<=steps;s++){
    int bj=-1; long long bd=0;
    for(int j=1;j<=N;j++){
      long long d=delt(j);
      if(tabu[j]>s && E+d>=bestE) continue;
      if(d<bd){bd=d;bj=j;}
    }
    if(bj<0){ // all tabu: pick any best
      for(int j=1;j<=N;j++){ long long d=delt(j); if(d<bd){bd=d;bj=j;} }
      if(bj<0)bj=1+rnd()%N;
    }
    flip(bj); tabu[bj]=s+5+rnd()%10;
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save("best_q8.txt",x);fprintf(stderr,"s=%lld NEWBEST %lld\n",s,bestE);stagn=0;}
    else stagn++;
    if(stagn>4000){ // intensify: quench from best with kick
      memcpy(x,bestx,sizeof(int)*(N+1)); initg();
      int k=3+rnd()%6; for(int t=0;t<k;t++)x[1+rnd()%N]*=-1;
      initg(); quenchfull();
      if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save("best_q8.txt",x);fprintf(stderr,"quench NEWBEST %lld\n",bestE);}
      memset(tabu,0,sizeof tabu); stagn=0;
    }
    if(s%2000000==0){ quench1(); if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save("best_q8.txt",x);} memcpy(x,bestx,sizeof(int)*(N+1)); initg(); memset(tabu,0,sizeof tabu); fprintf(stderr,"s=%lld best=%lld\n",s,bestE); }
  }
  fprintf(stderr,"BEST %lld score %lld\n",bestE,(long long)(1000000000LL/bestE));
  return 0;
}
