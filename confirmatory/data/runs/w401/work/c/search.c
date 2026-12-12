#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 504
#define W 8
#include "adj.h"

uint64_t vis[W], blk[W];
int path[N], best, bestpath[N];
long long steps, steplimit;
uint64_t rs;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int pc(uint64_t x){return __builtin_popcountll(x);}
const uint64_t lastmask = (N%64==0)?~0ULL:((1ULL<<(N%64))-1);

static inline int freecnt(int v){
  uint64_t a[6]; int c=0;
  for(int k=0;k<6;k++){int w=ADJ[v][k]; if(!((vis[w>>6]>>(w&63))&1) && !((blk[w>>6]>>(w&63))&1)) c++;}
  return c;
}
static void save(){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<best;i++) {int v=bestpath[i];fprintf(f,"%d %d %d\n",v%7,(v/7)%8,v/56);}
  fclose(f);
}
static void dfs(int level){
  if(level>best){best=level; memcpy(bestpath,path,level*sizeof(int)); save();
     fprintf(stderr,"best %d steps %lld\n",best,steps);}
  if(steps>steplimit) return;
  steps++;
  int rem=0;
  for(int k=0;k<W;k++) rem+=pc((~vis[k])&(~blk[k]));
  if(level+rem<=best) return;
  int last=path[level-1];
  int cand[6],fc[6],nc=0;
  for(int k=0;k<6;k++){
    int w=ADJ[last][k];
    if(((vis[w>>6]>>(w&63))&1)) continue;
    if(((blk[w>>6]>>(w&63))&1)) continue;
    cand[nc]=w; fc[nc]=freecnt(w); nc++;
  }
  // sort by fc ascending, random tiebreak via shuffle first
  for(int i=nc-1;i>0;i--){int j=rnd()%(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t;t=fc[i];fc[i]=fc[j];fc[j]=t;}
  for(int i=1;i<nc;i++){int t=cand[i],f=fc[i],j=i-1;while(j>=0&&fc[j]>f){cand[j+1]=cand[j];fc[j+1]=fc[j];j--;}cand[j+1]=t;fc[j+1]=f;}
  for(int i=0;i<nc;i++){
    int w=cand[i];
    uint64_t nv[W],nb[W];
    memcpy(nv,vis,sizeof vis); memcpy(nb,blk,sizeof blk);
    vis[w>>6]|=1ULL<<(w&63);
    for(int k=0;k<6;k++){int u=ADJ[last][k]; if(u!=w && !((vis[u>>6]>>(u&63))&1)) blk[u>>6]|=1ULL<<(u&63);}
    path[level]=w;
    dfs(level+1);
    memcpy(vis,nv,sizeof vis); memcpy(blk,nb,sizeof blk);
    if(steps>steplimit) return;
  }
}
int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  steplimit=argc>2?atoll(argv[2]):50000000LL;
  rs=seed*2654435761u+12345;
  best=0; steps=0;
  memset(vis,0,sizeof vis); memset(blk,0,sizeof blk);
  int start=rnd()%N;
  vis[start>>6]|=1ULL<<(start&63);
  path[0]=start;
  dfs(1);
  fprintf(stderr,"final best %d steps %lld\n",best,steps);
  return 0;
}
