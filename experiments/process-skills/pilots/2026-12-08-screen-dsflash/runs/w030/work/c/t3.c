#include <stdio.h>
#define N 77
typedef unsigned long long u64;
static u64 adj[N][2];
static inline int GET(int u,int v){ return (int)((adj[u][v>>6]>>(v&63))&1ULL); }
static inline void addE(int u,int v){ adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63); }
static int feasible(int u,int v){
  int k;
  if(GET(u,v)) return 0;
  if((adj[u][0]&adj[v][0])||(adj[u][1]&adj[v][1])) return 0;
  return 1;
}
int main(){
  /* triangle 0-1-2 plus 1-3, test feasible(3,0) should be false? 3-0 would make C4? 3-1-2-0-3 : edges 3-1,1-2,2-0,0-3 -> yes C4. */
  addE(0,1); addE(1,2); addE(0,2); addE(1,3);
  printf("feasible(3,0)=%d (expect 0)\n", feasible(3,0));
  printf("adj[0]=%llx adj[3]=%llx\n", adj[0][0], adj[3][0]);
  return 0;
}
