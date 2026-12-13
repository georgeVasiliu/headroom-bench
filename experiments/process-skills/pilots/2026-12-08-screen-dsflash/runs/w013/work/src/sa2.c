#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 77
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
static int m=0;
static long cyc(int u,int v){
 long c=0;
 { u64 mu=~(1ULL<<(u&63)); int su=u>>6;
   for(int i=0;i<deg[u];i++){int a=nbr[u][i]; if(a==v)continue;
     u64 x=adj[a][0]&adj[v][0], y=adj[a][1]&adj[v][1];
     if(su==0)x&=mu; else y&=mu;
     c+=__builtin_popcountll(x)+__builtin_popcountll(y);}}
 { u64 mu=~(1ULL<<(u&63)),mv=~(1ULL<<(v&63)); int su=u>>6,sv=v>>6;
   for(int i=0;i<deg[v];i++){int a=nbr[v][i]; if(a==u)continue;
     u64 ma=~(1ULL<<(a&63)); int sa=a>>6;
     for(int j=0;j<deg[a];j++){int b=nbr[a][j]; if(b==u||b==v)continue;
       u64 x=adj[b][0]&adj[u][0], y=adj[b][1]&adj[u][1];
       if(su==0)x&=mu;else y&=mu;
       if(sv==0)x&=mv;else y&=mv;
       if(sa==0)x&=ma;else y&=ma;
       if(x|y)c++;}}}
 return c;}
static long V=0;
static u64 rs;
static inline u64 rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int k){return (int)(rnd()%(u64)k);}
static int bestm=-1;
static void saveBest(void){bestm=m;
 FILE*f=fopen("/work/best.txt","w");
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if(isedge(i,j))fprintf(f,"%d %d\n",i,j);
 fclose(f);printf("best %d\n",bestm);fflush(stdout);}
static long recomputeV(void){long v=0;
 for(int i=0;i<N;i++)for(int a=0;a<deg[i];a++){int j=nbr[i][a]; if(j<i)continue; }
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if(isedge(i,j)){remEdge(i,j);v+=cyc(i,j);addEdge(i,j);}
 return v;}
int main(int argc,char**argv){
 double TL=atof(argv[1]); rs=atoll(argv[2])*2654435761ULL+88172645463325252ULL;
 double lam=atof(argv[3]);
 // load valid seed from file
 FILE*f=fopen(argv[4],"r"); int u,v;
 while(fscanf(f,"%d %d",&u,&v)==2){addEdge(u,v);m++;}
 fclose(f);
 V=recomputeV();
 printf("start m=%d V=%ld\n",m,V);fflush(stdout);
 double t0=(double)clock()/CLOCKS_PER_SEC;
 long long it=0;
 while(1){
  double el=(double)clock()/CLOCKS_PER_SEC-t0;
  if(el>=TL)break;
  double frac=fmod(el,TL/10.0)/(TL/10.0);
  double T=1.5*exp(-5.0*frac)+0.05;
  for(int k=0;k<50000;k++){
   it++;
   int a=rndi(N),b=rndi(N); if(a==b){k--;continue;}
   int wasE=isedge(a,b); long c; double d;
   if(wasE){remEdge(a,b);c=cyc(a,b);d=-1.0+lam*(double)c;}
   else{c=cyc(a,b);d=1.0-lam*(double)c;}
   int acc=(d>0)||(rnd()%1000000<1000000.0*exp(d/T));
   if(acc){if(wasE){m--;V-=c;}else{addEdge(a,b);m++;V+=c;}}
   else{if(wasE)addEdge(a,b);}
   if(V==0&&m>bestm)saveBest();
  }
  long rv=recomputeV();
  printf("el=%.1f m=%d V=%ld rV=%ld T=%.2f best=%d\n",el,m,V,rv,T,bestm);fflush(stdout);
 }
 printf("iters=%lld best=%d\n",it,bestm);
 return 0;}
