#define N 77
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <string.h>
typedef unsigned long long u64;
static u64 adj[N][2];
static int deg[N], nbr[N][N];
static inline int isedge(int u,int v){return (adj[u][v>>6]>>(v&63))&1ULL;}
static inline void setbit(int u,int v){adj[u][v>>6]|=1ULL<<(v&63);}
static inline void clrbit(int u,int v){adj[u][v>>6]&=~(1ULL<<(v&63));}
static void addEdge(int u,int v){setbit(u,v);setbit(v,u);nbr[u][deg[u]++]=v;nbr[v][deg[v]++]=u;}
static void remEdge(int u,int v){clrbit(u,v);clrbit(v,u);
 for(int i=0;i<deg[u];i++)if(nbr[u][i]==v){nbr[u][i]=nbr[u][--deg[u]];break;}
 for(int i=0;i<deg[v];i++)if(nbr[v][i]==u){nbr[v][i]=nbr[v][--deg[v]];break;}}
static long cyc4(int u,int v){long c=0;u64 mu=~(1ULL<<(u&63));int su=u>>6;
 for(int i=0;i<deg[u];i++){int a=nbr[u][i]; if(a==v)continue;
  u64 x=adj[a][0]&adj[v][0],y=adj[a][1]&adj[v][1];
  if(su==0)x&=mu;else y&=mu; c+=__builtin_popcountll(x)+__builtin_popcountll(y);} return c;}
static long cyc5(int u,int v){long c=0;u64 mu=~(1ULL<<(u&63)),mv=~(1ULL<<(v&63));int su=u>>6,sv=v>>6;
 for(int i=0;i<deg[v];i++){int a=nbr[v][i];if(a==u)continue;u64 ma=~(1ULL<<(a&63));int sa=a>>6;
  for(int j=0;j<deg[a];j++){int b=nbr[a][j];if(b==u||b==v)continue;
   u64 x=adj[b][0]&adj[u][0],y=adj[b][1]&adj[u][1];
   if(su==0)x&=mu;else y&=mu; if(sv==0)x&=mv;else y&=mv; if(sa==0)x&=ma;else y&=ma;
   c+=__builtin_popcountll(x)+__builtin_popcountll(y);}} return c;}
static inline long cyc(int u,int v){return cyc4(u,v)+cyc5(u,v);}
static long trueV(void){long s4=0,s5=0;
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if(isedge(i,j)){remEdge(i,j);s4+=cyc4(i,j);s5+=cyc5(i,j);addEdge(i,j);}
 return s4/4+s5/5;}
static int m=0; static long V=0;
static u64 rs;
static inline u64 rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int k){return (int)(rnd()%(u64)k);}
static char OUTF[256];
static u64 badj[N][2]; static int bdeg[N], bnbr[N][N]; static int bm=-1;
static int bestm=-1;
static void saveBest(void){bestm=m;bm=m;memcpy(badj,adj,sizeof(adj));memcpy(bdeg,deg,sizeof(deg));memcpy(bnbr,nbr,sizeof(nbr));
 FILE*f=fopen(OUTF,"w");
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if(isedge(i,j))fprintf(f,"%d %d\n",i,j);
 fclose(f);printf("best %d (V=0)\n",bestm);fflush(stdout);}
int main(int argc,char**argv){
 double TL=atof(argv[1]); rs=atoll(argv[2])*2654435761ULL+88172645463325252ULL;
 double lam=atof(argv[3]); double T0=atof(argv[4]), T1=atof(argv[5]);
 strcpy(OUTF,argv[7]);
 if(strcmp(argv[6],"none")!=0){FILE*f=fopen(argv[6],"r");int u,v;
 while(fscanf(f,"%d %d",&u,&v)==2){addEdge(u,v);m++;}
 fclose(f);}
 V=trueV();
 printf("start m=%d V=%ld\n",m,V);fflush(stdout);
 double t0=(double)clock()/CLOCKS_PER_SEC;
 long long it=0; long nacc=0;
 const double cyc_len=TL/12.0;
 while(1){
  double el=(double)clock()/CLOCKS_PER_SEC-t0;
  if(el>=TL)break;
  long cycno=(long)(el/cyc_len);
  static long lastcyc=-1;
  if(cycno!=lastcyc){lastcyc=cycno;
    if(bm>0&&rnd()%100<70){memcpy(adj,badj,sizeof(adj));memcpy(deg,bdeg,sizeof(deg));memcpy(nbr,bnbr,sizeof(nbr));m=bm;V=0;}}
  double frac=fmod(el,cyc_len)/cyc_len;
  double T=T0*exp(log(T1/T0)*frac);
  for(int k=0;k<20000;k++){
   it++;
   int a=rndi(N),b=rndi(N); if(a==b){k--;continue;}
   int wasE=isedge(a,b); long c; double d;
   if(wasE){remEdge(a,b);c=cyc(a,b);d=-1.0+lam*(double)c;}
   else{c=cyc(a,b);d=1.0-lam*(double)c;}
   int acc=(d>0)||(rnd()%1000000<1000000.0*exp(d/T));
   if(acc){nacc++;if(wasE){m--;V-=c;}else{addEdge(a,b);m++;V+=c;}}
   else{if(wasE)addEdge(a,b);}
   if(V==0&&m>bestm)saveBest();
  }
 }
 printf("iters=%lld acc=%ld best=%d V=%ld trueV=%ld m=%d\n",it,nacc,bestm,V,trueV(),m);
 return 0;}
