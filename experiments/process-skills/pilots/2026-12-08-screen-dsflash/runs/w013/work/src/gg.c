#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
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
static int cyc4(int u,int v){
 int c=0; u64 mu=~(1ULL<<(u&63)); int sh=u>>6; 
 for(int i=0;i<deg[u];i++){int a=nbr[u][i];
  u64 x0=adj[a][0]&adj[v][0], x1=adj[a][1]&adj[v][1];
  if(sh==0) x0&=mu; else x1&=mu;
  c+=__builtin_popcountll(x0)+__builtin_popcountll(x1);}
 return c;}
static int cyc5(int u,int v){
 int c=0; u64 mu=~(1ULL<<(u&63)), mv=~(1ULL<<(v&63)); int su=u>>6, sv=v>>6;
 for(int i=0;i<deg[u];i++){int a=nbr[u][i];
  for(int j=0;j<deg[v];j++){int cc=nbr[v][j]; if(cc==a)continue;
   u64 x0=adj[a][0]&adj[cc][0], x1=adj[a][1]&adj[cc][1];
   if(su==0)x0&=mu;else x1&=mu;
   if(sv==0)x0&=mv;else x1&=mv;
   if(x0|x1)c++;}}
 return c;}
static int conflicts(int u,int v){return cyc4(u,v)+cyc5(u,v);}
static int pairs[3000][2],np=0;
static int m=0;
static void buildpairs(void){for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){pairs[np][0]=i;pairs[np][1]=j;np++;}}
static u64 rs=88172645463325252ULL;
static inline u64 rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int order[3000];
int main(int argc,char**argv){
 buildpairs(); long trials=atol(argv[1]); rs^=(u64)time(NULL)*1000003ULL;
 int best=-1; static u64 bestadj[N][2];
 for(int i=0;i<N;i++){deg[i]=0;adj[i][0]=adj[i][1]=0;}
 for(long t=0;t<trials;t++){
  for(int i=0;i<N;i++){deg[i]=0;adj[i][0]=adj[i][1]=0;}
  m=0;
  for(int i=0;i<np;i++)order[i]=i;
  for(int i=np-1;i>0;i--){int j=rnd()%(i+1);int tmp=order[i];order[i]=order[j];order[j]=tmp;}
  for(int i=0;i<np;i++){int u=pairs[order[i]][0],v=pairs[order[i]][1];
   if(isedge(u,v))continue;
   if(conflicts(u,v)==0)addEdge(u,v),m++;}
  if(m>best){best=m;memcpy(bestadj,adj,sizeof(adj));
   printf("greedy trial %ld m=%d\n",t,m);fflush(stdout);}
 }
 printf("BEST %d\n",best);
 FILE*f=fopen("/work/gr.txt","w");
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if((adj[i][j>>6]>>(j&63))&1ULL)fprintf(f,"%d %d\n",i,j);
 // actually write best
 fclose(f);
 f=fopen("/work/gr_best.txt","w");
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if((bestadj[i][j>>6]>>(j&63))&1ULL)fprintf(f,"%d %d\n",i,j);
 fclose(f);
 return 0;}
