#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 77
static uint64_t adj[N][2];
static uint8_t cn[N][N];
static int deg[N]; static int m;
static inline int bit(const uint64_t a[2], int i){ return (int)((a[i>>6]>>(i&63))&1ULL); }
static int ok(int u,int v){
  if((adj[u][0]&adj[v][0])|(adj[u][1]&adj[v][1])) return 0;
  for(int w=0;w<N;w++){ int x=cn[u][w]; if(!x) continue; int y=cn[v][w]; if(!y) continue; x--;y--; if(x!=y&&x!=v&&y!=u) return 0; }
  return 1;
}
static void add_edge(int u,int v){
  adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63);
  deg[u]++; deg[v]++; m++;
  for(int w=0;w<N;w++) if(w!=v && bit(adj[u],w)){ cn[w][v]=u+1; cn[v][w]=u+1; }
  for(int w=0;w<N;w++) if(w!=u && bit(adj[v],w)){ cn[w][u]=v+1; cn[u][w]=v+1; }
}
static void del_edge(int u,int v){
  adj[u][v>>6]&=~(1ULL<<(v&63)); adj[v][u>>6]&=~(1ULL<<(u&63));
  deg[u]--; deg[v]--; m--;
  for(int w=0;w<N;w++) if(w!=v && bit(adj[u],w)){ cn[w][v]=0; cn[v][w]=0; }
  for(int w=0;w<N;w++) if(w!=u && bit(adj[v],w)){ cn[w][u]=0; cn[u][w]=0; }
}
/* brute force validity */
static int valid(void){
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){
    int c=0; for(int w=0;w<N;w++) if(bit(adj[a],w)&&bit(adj[b],w)) c++;
    if(c>1) return 0;
  }
  /* 5-cycles: for each edge a-b, path of length 4 */
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++) if(bit(adj[a],b)){
    for(int x=0;x<N;x++) if(x!=a&&x!=b&&bit(adj[a],x)){
      for(int w=0;w<N;w++) if(w!=a&&w!=b&&w!=x&&bit(adj[x],w)){
        for(int y=0;y<N;y++) if(y!=a&&y!=b&&y!=x&&y!=w&&bit(adj[w],y)&&bit(adj[y],b)) return 0;
      }
    }
  }
  return 1;
}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int a,b; memset(adj,0,sizeof adj); memset(cn,0,sizeof cn); m=0;
  while(fscanf(f,"%d %d",&a,&b)==2) add_edge(a,b);
  fclose(f);
  printf("m=%d valid=%d\n",m,valid());
  /* check cn consistency */
  int bad=0;
  for(int a=0;a<N;a++)for(int b=0;b<N;b++){
    int c=-1; for(int w=0;w<N;w++) if(bit(adj[a],w)&&bit(adj[b],w)){ if(c>=0){c=-2;break;} c=w; }
    int e = cn[a][b]?cn[a][b]-1:-1;
    if(c!=e){ if(bad<5) printf("cn mismatch %d %d brute=%d tbl=%d\n",a,b,c,e); bad++; }
  }
  printf("cn bad %d\n",bad);
  return 0;
}
