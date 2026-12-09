#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 77
typedef unsigned long long u64;
static u64 adj[N][2];
static signed char cnm[N][N];
static int deg[N];
static int eu[3001], ev[3001], ne;
static int beu[3001], bev[3001], bne;
static u64 rs;
static double tlimit;
static inline u64 rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd()%(u64)m); }
static inline int has(int u,int v){ return (int)((adj[u][v>>6]>>(v&63))&1ULL); }

static int can_add(int a,int b){
  int la[80],lb[80],na=0,nb=0,i,j;
  if(has(a,b)) return 0;
  if(cnm[a][b]>=0) return 0;
  for(i=0;i<N;i++) if(has(a,i)) la[na++]=i;
  for(i=0;i<N;i++) if(has(b,i)) lb[nb++]=i;
  for(i=0;i<nb;i++){ int w=lb[i];
    for(j=0;j<na;j++){ int y=la[j];
      int x;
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
static void load_best(void){
  int i;
  clear_graph();
  for(i=0;i<bne;i++) add_edge(beu[i],bev[i]);
}
static void save_best(const char*fn){
  FILE*f=fopen(fn,"w"); int i;
  for(i=0;i<bne;i++) fprintf(f,"%d %d\n",beu[i],bev[i]);
  fclose(f);
}
static int pairs[N*(N-1)/2][2], npairs;
static int perm[N*(N-1)/2];
static void init_pairs(void){
  int i,j; npairs=0;
  for(i=0;i<N;i++) for(j=i+1;j<N;j++){ pairs[npairs][0]=i; pairs[npairs][1]=j; perm[npairs]=npairs; npairs++; }
}
static void shuffle_perm(void){
  int i;
  for(i=npairs-1;i>0;i--){ int k=rndi(i+1); int t=perm[i]; perm[i]=perm[k]; perm[k]=t; }
}
static int greedy_add(void){
  int i,added=0;
  shuffle_perm();
  for(i=0;i<npairs;i++){ int p=perm[i]; int a=pairs[p][0], b=pairs[p][1];
    if(can_add(a,b)){ add_edge(a,b); added++; }
  }
  return added;
}
static void set_best(void){
  int i; bne=ne; for(i=0;i<ne;i++){ beu[i]=eu[i]; bev[i]=ev[i]; }
}
int main(int argc,char**argv){
  int i,seed=1,iters=0;
  const char*out = argc>2?argv[2]:"/work/solution.txt";
  tlimit = argc>1?atof(argv[1]):20.0;
  if(argc>3) seed=atoi(argv[3]);
  rs = 1234567ULL*(u64)seed + 987654321ULL;
  for(i=0;i<5;i++) rnd();
  init_pairs();
  clear_graph();
  bne=0;
  clock_t t0=clock();
  /* phase 1: random greedy restarts to find decent start */
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit*0.15) break;
    clear_graph();
    greedy_add();
    if(ne>bne){ set_best(); save_best(out); fprintf(stderr,"init %d\n",bne); }
  }
  load_best();
  /* phase 2: ILS */
  int noimp=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    iters++;
    int k=1+rndi(3);
    for(i=0;i<k && ne>0;i++) del_edge(rndi(ne));
    greedy_add();
    if(ne>bne){ set_best(); save_best(out); fprintf(stderr,"iter %d -> %d\n",iters,bne); noimp=0; }
    else { noimp++; }
    if(ne>bne-2 && ne<=bne){ /* keep current as new base sometimes */
      if(rndi(4)==0) set_best();
    }
    if(noimp>20000){
      /* full restart */
      clear_graph(); greedy_add(); set_best(); save_best(out); noimp=0;
    }
    if(ne<bne) load_best();
  }
  fprintf(stderr,"final %d iters %d\n",bne,iters);
  save_best(out);
  return 0;
}
