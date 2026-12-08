#define N 77
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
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
   if(x|y)c++;}} return c;}
int main(int argc,char**argv){
 FILE*f=fopen(argv[1],"r");int u,v;while(fscanf(f,"%d %d",&u,&v)==2)addEdge(u,v);fclose(f);
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if(isedge(i,j)){remEdge(i,j);printf("%d %d %ld %ld\n",i,j,cyc4(i,j),cyc5(i,j));addEdge(i,j);}
 return 0;}
