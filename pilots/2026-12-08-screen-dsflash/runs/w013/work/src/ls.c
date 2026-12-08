#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#define N 77
typedef unsigned long long u64;
static u64 adj[N][2];
static int deg[N], nbr[N][N];
static int nbrS[N][N]; // for saved copy: use deg/nbr copies
static u64 adjS[N][2]; static int degS[N], nbrSC[N][N];
static inline int isedge(int u,int v){return (adj[u][v>>6]>>(v&63))&1ULL;}
static inline void setbit(int u,int v){adj[u][v>>6]|=1ULL<<(v&63);}
static inline void clrbit(int u,int v){adj[u][v>>6]&=~(1ULL<<(v&63));}
static void addEdge(int u,int v){setbit(u,v);setbit(v,u);nbr[u][deg[u]++]=v;nbr[v][deg[v]++]=u;}
static void remEdge(int u,int v){clrbit(u,v);clrbit(v,u);
 for(int i=0;i<deg[u];i++)if(nbr[u][i]==v){nbr[u][i]=nbr[u][--deg[u]];break;}
 for(int i=0;i<deg[v];i++)if(nbr[v][i]==u){nbr[v][i]=nbr[v][--deg[v]];break;}}
static int m=0;
// count 4-cycles through uv (uv not edge), also record one witness
static int cyc4(int u,int v,int*wa,int*wb){
 int c=0; u64 mu=~(1ULL<<(u&63)); int sh=u>>6;
 for(int i=0;i<deg[u];i++){int a=nbr[u][i];
  u64 x0=adj[a][0]&adj[v][0], x1=adj[a][1]&adj[v][1];
  if(sh==0)x0&=mu;else x1&=mu;
  if(x0|x1){c++; if(wa&&!*wa){ // find b
     for(int j=0;j<deg[v];j++){int b=nbr[v][j]; if(b==u)continue; if(isedge(a,b)){*wa=a;*wb=b;break;}}}}}
 return c;}
static int cyc5(int u,int v,int*wa,int*wb,int*wc){
 int c=0; u64 mu=~(1ULL<<(u&63)), mv=~(1ULL<<(v&63)); int su=u>>6,sv=v>>6;
 for(int i=0;i<deg[u];i++){int c2=nbr[u][i];
  for(int j=0;j<deg[v];j++){int a=nbr[v][j]; if(a==c2)continue;
   u64 x0=adj[a][0]&adj[c2][0], x1=adj[a][1]&adj[c2][1];
   if(su==0)x0&=mu;else x1&=mu;
   if(sv==0)x0&=mv;else x1&=mv;
   if(x0|x1){c++; if(wa&&!*wa){ // witness: a in N(v), c2 in N(u)
     for(int k=0;k<deg[a];k++){int b=nbr[a][k]; if(b==u||b==v)continue; if(isedge(b,c2)){*wa=a;*wb=c2;*wc=b;break;}}}}}}
 return c;}
static int conflicts(int u,int v){return cyc4(u,v,0,0)+cyc5(u,v,0,0,0);}
static int P[3000][2],np=0;
static u64 rs=88172645463325252ULL;
static inline u64 rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int k){return (int)(rnd()%(u64)k);}
static int order[3000];
static int bestm=-1; static u64 bestadj[N][2];
static int curv=-1;

static int greedyPass(void){ // one random pass adding valid edges
 for(int i=0;i<np;i++)order[i]=i;
 for(int i=np-1;i>0;i--){int j=rndi(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
 int added=0;
 for(int i=0;i<np;i++){int u=P[order[i]][0],v=P[order[i]][1];
  if(isedge(u,v))continue;
  if(conflicts(u,v)==0){addEdge(u,v);m++;added++;}}
 return added;
}
static void saveState(void){memcpy(adjS,adj,sizeof(adj));memcpy(degS,deg,sizeof(deg));memcpy(nbrSC,nbr,sizeof(nbr));curv=m;}
static void loadState(void){memcpy(adj,adjS,sizeof(adj));memcpy(deg,degS,sizeof(deg));memcpy(nbr,nbrSC,sizeof(nbr));m=curv;}
static void saveBest(void){memcpy(bestadj,adj,sizeof(adj));bestm=m;
 FILE*f=fopen("/work/best.txt","w");
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if(isedge(i,j))fprintf(f,"%d %d\n",i,j);
 fclose(f);
 printf("best %d  t=%.1f\n",bestm,(double)clock()/CLOCKS_PER_SEC);fflush(stdout);}
static void reset(void){for(int i=0;i<N;i++){deg[i]=0;adj[i][0]=adj[i][1]=0;}m=0;}

static void fixAdd(int u,int v){
 int guard=0;
 while(guard++<200){
  int wa=0,wb=0,wc=0;
  int c4=cyc4(u,v,&wa,&wb);
  if(c4){ // cycle u-v-b-a-u (a in N(u), b in N(v)); remove one of: a-b, a-u, v-b
    int ch=rndi(3);
    if(ch==0)remEdge(wa,wb); else if(ch==1)remEdge(u,wa); else remEdge(v,wb);
    m--; continue;}
  int c5=cyc5(u,v,&wa,&wb,&wc);
  if(c5){ // a in N(v), c in N(u), b common: edges v-a, a-b, b-c, c-u
    int ch=rndi(4);
    if(ch==0)remEdge(v,wa); else if(ch==1)remEdge(wa,wc); else if(ch==2)remEdge(wc,wb); else remEdge(wb,u);
    m--; continue;}
  addEdge(u,v); m++; return;
 }
}

int main(int argc,char**argv){
 double TL=atof(argv[1]); rs^=(u64)time(NULL)*1000003ULL;
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){P[np][0]=i;P[np][1]=j;np++;}
 reset(); greedyPass();
 for(int t=0;t<200;t++){reset();greedyPass(); if(m>bestm){bestm=m;memcpy(bestadj,adj,sizeof(adj));}}
 printf("init best %d\n",bestm);fflush(stdout);
 saveState();
 long it=0; double t0=(double)clock()/CLOCKS_PER_SEC;
 while(((double)clock()/CLOCKS_PER_SEC - t0) < TL){
  it++;
  saveState();
  int mode=rndi(10);
  if(mode<4){ // ruin k edges
   int k=1+rndi(4);
   for(int i=0;i<k && m>0;i++){int u=rndi(N); if(deg[u]==0)continue; int v=nbr[u][rndi(deg[u])]; remEdge(u,v);m--;}
  } else { // targeted add
   for(int rep=0;rep<1;rep++){
    int u=rndi(N),v=rndi(N); if(u==v)continue; if(isedge(u,v))continue;
    fixAdd(u,v);}
  }
  greedyPass();
  if(m>curv || (m==curv && (rnd()&1))){ /* keep */ curv=m; if(m>bestm)saveBest(); }
  else loadState();
 }
 printf("done it=%ld best=%d\n",it,bestm);
 return 0;}
