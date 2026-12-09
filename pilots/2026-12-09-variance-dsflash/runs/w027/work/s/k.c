#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <setjmp.h>
#include <stdint.h>
#define N 504
#define W 8
int X=7,Y=8,Z=9;
int adj[N][6];
uint64_t adjb[N][W];
static inline int vid(int x,int y,int z){return (x*Y+y)*Z+z;}
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rn(int n){return (int)(rnd()%(unsigned long long)n);}
int inpath[N], adjcnt[N], free0;
int path[N], plen, best[N], blen=0;
static inline void addv(int v){inpath[v]=1;if(adjcnt[v]==0)free0--;for(int i=0;i<6;i++){int u=adj[v][i];if(adjcnt[u]==0)free0--;adjcnt[u]++;}}
static inline void remv(int v){inpath[v]=0;if(adjcnt[v]==0)free0++;for(int i=0;i<6;i++){int u=adj[v][i];adjcnt[u]--;if(adjcnt[u]==0)free0++;}}
jmp_buf jb; long nodes,budget; int useconn=1;
int compsize(int e){
  uint64_t usable[W],front[W],vis[W],nf[W];
  for(int w=0;w<W;w++){usable[w]=0;vis[w]=0;front[w]=0;}
  for(int u=0;u<N;u++) if(!inpath[u]&&adjcnt[u]==0) usable[u>>6]|=1ULL<<(u&63);
  int bit=e>>6;uint64_t m=1ULL<<(e&63);
  usable[bit]|=m; front[bit]=m; vis[bit]=m;
  int cnt=1;
  while(1){
    int any=0;for(int w=0;w<W;w++)nf[w]=0;
    for(int w=0;w<W;w++){uint64_t f=front[w];while(f){int b=__builtin_ctzll(f);f&=f-1;int u=(w<<6)+b;for(int j=0;j<W;j++)nf[j]|=adjb[u][j];}}
    for(int w=0;w<W;w++){nf[w]&=usable[w]&~vis[w];if(nf[w])any=1;}
    if(!any)break;
    for(int w=0;w<W;w++){vis[w]|=nf[w];front[w]=nf[w];}
    for(int w=0;w<W;w++)cnt+=__builtin_popcountll(nf[w]);
  }
  return cnt;
}
void dfs(){
  if(++nodes>budget) longjmp(jb,1);
  if(plen>blen){blen=plen;memcpy(best,path,sizeof(int)*plen);}
  if(plen+free0+1<=blen)return;
  if(useconn&&plen+compsize(path[plen-1])<=blen)return;
  int e=path[plen-1];
  int cand[6],nc=0;
  for(int i=0;i<6;i++){int u=adj[e][i];if(!inpath[u]&&adjcnt[u]==1)cand[nc++]=u;}
  for(int i=nc-1;i>0;i--){int j=rn(i+1),t=cand[i];cand[i]=cand[j];cand[j]=t;}
  for(int i=0;i<nc;i++){addv(cand[i]);path[plen++]=cand[i];dfs();plen--;remv(cand[i]);}
}
void setprefix(int k){
  memset(inpath,0,sizeof inpath);memset(adjcnt,0,sizeof adjcnt);free0=N;plen=0;
  for(int i=0;i<k;i++){path[plen++]=best[i];addv(best[i]);}
}
void saveres(){
  FILE*f=fopen("best.txt","w");for(int i=0;i<blen;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(Y*Z),(v/Z)%Y,v%Z);}fclose(f);
}
int main(int argc,char**argv){
  long iters=atol(argv[1]); long b=atol(argv[2]); int trunc=atoi(argv[3]);
  rs = argc>4?strtoull(argv[4],0,10):88172645463325252ULL;
  useconn=argc>5?atoi(argv[5]):1;
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
    int v=vid(x,y,z),d=0;
    for(int k=0;k<3;k++){int dd=(k==0?X:(k==1?Y:Z));for(int s=-1;s<=1;s+=2){int w[3]={x,y,z};w[k]=(w[k]+s+dd)%dd;adj[v][d++]=vid(w[0],w[1],w[2]);}}
    for(int j=0;j<W;j++)adjb[v][j]=0;
    for(int i=0;i<6;i++)adjb[v][adj[v][i]>>6]|=1ULL<<(adj[v][i]&63);
  }
  for(int it=0;it<20000;it++){
    memset(inpath,0,sizeof inpath);memset(adjcnt,0,sizeof adjcnt);free0=N;plen=0;
    int v=rn(N);path[plen++]=v;addv(v);
    while(1){int e=path[plen-1];int cand[6],nc=0;
      for(int i=0;i<6;i++){int u=adj[e][i];if(!inpath[u]&&adjcnt[u]==1)cand[nc++]=u;}
      if(!nc)break;int p=cand[rn(nc)];addv(p);path[plen++]=p;}
    if(plen>blen){blen=plen;memcpy(best,path,sizeof(int)*plen);}
  }
  printf("after greedy %d\n",blen);
  int last=blen;
  for(long it=0;it<iters;it++){
    int k;
    if(blen<=1)k=0; else {int lo=blen-trunc; if(lo<1)lo=1; k=lo+rn(blen-lo);}
    setprefix(k);
    nodes=0;budget=b;
    if(!setjmp(jb))dfs();
    if(blen>last){last=blen;saveres();printf("it %ld blen %d\n",it,blen);}
  }
  saveres();
  printf("final %d\n",blen);
}
