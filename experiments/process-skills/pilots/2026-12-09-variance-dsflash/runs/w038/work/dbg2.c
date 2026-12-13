#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 77
static uint64_t adj[N][2];
static uint8_t cn[N][N];
static int m;
static inline int bit(const uint64_t a[2], int i){ return (int)((a[i>>6]>>(i&63))&1ULL); }
static int ok(int u,int v){
  if((adj[u][0]&adj[v][0])|(adj[u][1]&adj[v][1])) return 0;
  for(int w=0;w<N;w++){ int x=cn[u][w]; if(!x) continue; int y=cn[v][w]; if(!y) continue; x--;y--; if(x!=y&&x!=v&&y!=u) return 0; }
  return 1;
}
static void add_edge(int u,int v){
  adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63); m++;
  for(int w=0;w<N;w++) if(w!=v && bit(adj[u],w)){ cn[w][v]=u+1; cn[v][w]=u+1; }
  for(int w=0;w<N;w++) if(w!=u && bit(adj[v],w)){ cn[w][u]=v+1; cn[u][w]=v+1; }
}
static int c4free(void){ for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){ int c=0; for(int w=0;w<N;w++) if(bit(adj[a],w)&&bit(adj[b],w)) c++; if(c>1) return 0;} return 1; }
static int c5free(void){
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++) if(bit(adj[a],b)){
    for(int x=0;x<N;x++) if(x!=a&&x!=b&&bit(adj[a],x)) for(int w=0;w<N;w++) if(w!=a&&w!=b&&w!=x&&bit(adj[x],w))
      for(int y=0;y<N;y++) if(y!=a&&y!=b&&y!=x&&y!=w&&bit(adj[w],y)&&bit(adj[y],b)) return 0; }
  return 1;
}
int main(){
  unsigned long long rs=12345; memset(adj,0,sizeof adj); memset(cn,0,sizeof cn); m=0;
  for(int it=0; it<3000; it++){
    int u=rs%N; rs=rs*6364136223846793005ULL+1442695040888963407ULL; int v=rs%N; rs=rs*6364136223846793005ULL+1442695040888963407ULL;
    if(u==v||bit(adj[u],v)) continue;
    int o=ok(u,v);
    if(o){ add_edge(u,v);
      if(!c4free()){ printf("C4 violated after add %d-%d at it %d\n",u,v,it); return 1;}
      if(!c5free()){ printf("C5 violated after add %d-%d at it %d\n",u,v,it); return 1;}
    }
  }
  printf("ok m=%d\n",m);
  return 0;
}
