#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 77
typedef unsigned long long u64;
static u64 adj[N][2];
static signed char cnm[N][N];
static int deg[N];
static int eu[3001], ev[3001], ne;
static u64 rs;
static inline u64 rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd()%(u64)m); }
static inline int has(int u,int v){ return (int)((adj[u][v>>6]>>(v&63))&1ULL); }
static int can_add(int a,int b){
  int la[80],lb[80],na=0,nb=0,i,j;
  u64 ba0,ba1;
  if(has(a,b)) return 0;
  if(cnm[a][b]>=0) return 0;
  ba0=adj[a][0]; ba1=adj[a][1];
  for(i=0;i<N;i++) if(has(a,i)) la[na++]=i;
  for(i=0;i<N;i++) if(has(b,i)) lb[nb++]=i;
  /* C4: edge between N(b)\{a} and N(a)\{b} */
  for(i=0;i<nb;i++){ int x=lb[i]; u64 m0,m1;
    if(x==a) continue;
    m0=adj[x][0]&ba0; m1=adj[x][1]&ba1;
    if(b<64) m0&=~(1ULL<<b); else m1&=~(1ULL<<(b-64));
    if(m0|m1) return 0;
  }
  /* C5: a-b-w-x-y-a */
  for(i=0;i<nb;i++){ int w=lb[i];
    for(j=0;j<na;j++){ int y=la[j]; int x;
      if(w==y) continue;
      x=cnm[w][y];
      if(x>=0 && x!=a && x!=b) return 0;
    }
  }
  return 1;
}
static void add_edge(int a,int b){
  int i;
  adj[a][b>>6]|=1ULL<<(b&63); adj[b][a>>6]|=1ULL<<(a&63);
  deg[a]++; deg[b]++;
  eu[ne]=a; ev[ne]=b; ne++;
  for(i=0;i<N;i++) if(i!=b && has(a,i)){ cnm[i][b]=a; cnm[b][i]=a; }
  for(i=0;i<N;i++) if(i!=a && has(b,i)){ cnm[i][a]=b; cnm[a][i]=b; }
}
static void del_edge(int idx){
  int a=eu[idx], b=ev[idx], i;
  adj[a][b>>6]&=~(1ULL<<(b&63)); adj[b][a>>6]&=~(1ULL<<(a&63));
  deg[a]--; deg[b]--;
  eu[idx]=eu[ne-1]; ev[idx]=ev[ne-1]; ne--;
  for(i=0;i<N;i++) if(i!=b && has(a,i)){ cnm[i][b]=-1; cnm[b][i]=-1; }
  for(i=0;i<N;i++) if(i!=a && has(b,i)){ cnm[i][a]=-1; cnm[a][i]=-1; }
  cnm[a][b]=-1; cnm[b][a]=-1;
}
static void clear_graph(void){
  int i,j;
  memset(adj,0,sizeof(adj)); memset(deg,0,sizeof(deg)); ne=0;
  for(i=0;i<N;i++) for(j=0;j<N;j++) cnm[i][j]=-1;
}
/* exact verifier-equivalent check */
static int fullcheck(void){
  int i,j,k,c;
  static signed char cn2[N][N];
  for(i=0;i<N;i++) for(j=0;j<N;j++) cn2[i][j]=-1;
  for(i=0;i<N;i++) for(j=i+1;j<N;j++){
    c=-1;
    for(k=0;k<N;k++) if(has(i,k)&&has(j,k)){ if(c>=0) return 0; c=k; }
    if(c!=cnm[i][j]) { fprintf(stderr,"cnm mismatch %d %d\n",i,j); return 0; }
    cn2[i][j]=c; cn2[j][i]=c;
  }
  c=0; for(i=0;i<N;i++) for(j=0;j<N;j++) c+=has(i,j); if(c!=2*ne) return 0;
  for(i=0;i<N;i++) for(j=i+1;j<N;j++) if(has(i,j)){
    for(k=0;k<N;k++){ if(k==i||k==j) continue;
      int x=cn2[i][k]; if(x<0||x==j) continue;
      int y=cn2[j][k]; if(y<0||y==i||y==x) continue;
      return 0; } }
  return 1;
}
