#define N 77
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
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
static int tst2verbose;
static long cyc5(int u,int v){long c=0;u64 mu=~(1ULL<<(u&63)),mv=~(1ULL<<(v&63));int su=u>>6,sv=v>>6;
 for(int i=0;i<deg[v];i++){int a=nbr[v][i];if(a==u)continue;u64 ma=~(1ULL<<(a&63));int sa=a>>6;
  for(int j=0;j<deg[a];j++){int b=nbr[a][j];if(b==u||b==v)continue;
   u64 x=adj[b][0]&adj[u][0],y=adj[b][1]&adj[u][1];
   if(su==0)x&=mu;else y&=mu; if(sv==0)x&=mv;else y&=mv; if(sa==0)x&=ma;else y&=ma;
   if(x|y){c++; if(tst2verbose)printf("   c5: u-%d-%d-%d-c u  (c candidates)\n",v,a,b);}}} return c;}
static int tst2verbose=0;
static int vis[N];
static long n4,n5;
static void dfs(int start,int curv,int d){
 if(d==4){ if(isedge(curv,start))n4++; return;}
 if(d==5){ return;}
 for(int i=0;i<deg[curv];i++){int w=nbr[curv][i]; if(vis[w])continue; if(w<start)continue;
  if(d==4-1&&0){} vis[w]=1;dfs(start,w,d+1);vis[w]=0;}
}
static void dfs5(int start,int curv,int d){
 if(d==5){ if(isedge(curv,start))n5++; return;}
 for(int i=0;i<deg[curv];i++){int w=nbr[curv][i]; if(vis[w])continue; if(w<start)continue;
  vis[w]=1;dfs5(start,w,d+1);vis[w]=0;}
}
static void brutecount(void){n4=0;n5=0;
 for(int s=0;s<N;s++){memset(vis,0,sizeof(vis));vis[s]=1;
  for(int i=0;i<deg[s];i++){int w=nbr[s][i]; if(w<s)continue; vis[w]=1; dfs(s,w,2); dfs5(s,w,2); vis[w]=0;}}}
int main(int argc,char**argv){
 FILE*f=fopen(argv[1],"r");int u,v;while(fscanf(f,"%d %d",&u,&v)==2)addEdge(u,v);fclose(f);
 printf("@4=%ld @5=%ld\n",n4,n5);
 // test: for pair 10,72
 int a=10,b=72;
 brutecount(); long A4=n4,A5=n5;
 addEdge(a,b);
 brutecount(); long B4=n4,B5=n5;
 remEdge(a,b);
 printf("brute delta4=%ld delta5=%ld ; cyc4=%ld cyc5=%ld\n",B4-A4,B5-A5,cyc4(a,b),cyc5(a,b));
 tst2verbose=1; printf("cyc5 details:\n"); cyc5(a,b);
 return 0;}
