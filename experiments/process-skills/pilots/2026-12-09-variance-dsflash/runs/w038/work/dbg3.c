#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 77
static uint64_t adj[N][2];
static int m;
static inline int bit(const uint64_t a[2], int i){ return (int)((a[i>>6]>>(i&63))&1ULL); }
static int c4pair(int*x,int*y){ for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){ int c=0; for(int w=0;w<N;w++) if(bit(adj[a],w)&&bit(adj[b],w)) c++; if(c>1){*x=a;*y=b;return 1;}} return 0; }
int main(){
  unsigned long long rs=12345; memset(adj,0,sizeof adj); m=0;
  for(int it=0; it<3000; it++){
    int u=rs%N; rs=rs*6364136223846793005ULL+1442695040888963407ULL; int v=rs%N; rs=rs*6364136223846793005ULL+1442695040888963407ULL;
    if(u==v||bit(adj[u],v)) continue;
    int bad = (adj[u][0]&adj[v][0])|(adj[u][1]&adj[v][1]);
    if(!bad){
      adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63); m++;
      int x,y; if(c4pair(&x,&y)){ printf("after add %d-%d C4 pair %d %d m=%d\n",u,v,x,y,m);
        for(int w=0;w<N;w++) if(bit(adj[x],w)&&bit(adj[y],w)) printf(" common %d ; adj[%d][%d]=%d adj[%d][%d]=%d\n",w,u,v>>6,(int)((adj[u][v>>6]>>(v&63))&1),v,u>>6,(int)((adj[v][u>>6]>>(u&63))&1));
        return 1; }
    }
  }
  printf("ok m=%d\n",m);
  return 0;
}
