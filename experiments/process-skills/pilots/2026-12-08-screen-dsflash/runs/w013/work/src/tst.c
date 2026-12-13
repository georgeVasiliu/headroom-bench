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
static int vis[N],path[N];
static long brute4(void){long c=0;for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){int k=0;
  for(int i=0;i<deg[a];i++)if(isedge(nbr[a][i],b))k++; c+=k*(k-1)/2;}return c;}
static long n5=0; static int depth;
static void dfs5(int start,int curv){
 if(depth==5){ if(isedge(curv,start))n5++; return;}
 for(int i=0;i<deg[curv];i++){int w=nbr[curv][i]; if(vis[w])continue; if(w<start)continue;
   vis[w]=1;depth++;dfs5(start,w);depth--;vis[w]=0;}
}
static long brute5(void){n5=0;for(int s=0;s<N;s++){memset(vis,0,sizeof(vis));vis[s]=1;depth=1;
  for(int i=0;i<deg[s];i++){int w=nbr[s][i]; if(w<s)continue; vis[w]=1;depth=2;dfs5(s,w);depth=1;vis[w]=0;}}
 return n5/2;}
static long recomputeV(void){long v=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if(isedge(i,j)){remEdge(i,j);v+=cyc(i,j);addEdge(i,j);}return v;}
static u64 rs=12345;
static inline u64 rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int main(int argc,char**argv){
 FILE*f=fopen(argv[1],"r");int u,v;while(fscanf(f,"%d %d",&u,&v)==2)addEdge(u,v);fclose(f);
 long V=0;
 printf("brute4=%ld brute5=%ld recompute=%ld\n",brute4(),brute5(),recomputeV());
 for(int t=0;t<2000;t++){
  int a=rnd()%N,b=rnd()%N; if(a==b){t--;continue;}
  int wasE=isedge(a,b); long c;
  if(wasE){remEdge(a,b);c=cyc(a,b);V-=c;}
  else{c=cyc(a,b);addEdge(a,b);V+=c;}
  if(t%50==0||1){
   long r=recomputeV(),b4=brute4(),b5=brute5();
   if(V!=r||V!=b4+b5){printf("t=%d move %d-%d wasE=%d c=%ld V=%ld recompute=%ld brute=%ld(%ld+%ld)\n",t,a,b,wasE,c,V,r,b4+b5,b4,b5);return 0;}
  }
 }
 printf("all consistent\n");return 0;}
