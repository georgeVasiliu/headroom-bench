#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define D0 7
#define D1 8
#define D2 9

static int A[N][6];
static int blk[N];
static unsigned char inp[N];
static int path[N], best[N];
static int bestlen = 0, len = 0, cnt_free = N;
static double T0, TLIM;
static unsigned long long rs = 88172645463325252ULL;
static unsigned long long xr(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static long long nodes = 0;
static int timedout = 0;

static void save(void){
  FILE *f = fopen("/work/solution.txt","w");
  for(int i=0;i<bestlen;i++){ int v=best[i]; fprintf(f,"%d %d %d\n", v/72, (v/9)%8, v%9); }
  fclose(f);
}

static inline void addv(int v){
  if(blk[v]==0) cnt_free--;
  inp[v]=1;
  for(int i=0;i<6;i++){ int w=A[v][i]; if(!inp[w]){ if(blk[w]==0) cnt_free--; blk[w]++; } }
}
static inline void undov(int v){
  inp[v]=0;
  for(int i=0;i<6;i++){ int w=A[v][i]; if(!inp[w]){ blk[w]--; if(blk[w]==0) cnt_free++; } }
  if(blk[v]==0) cnt_free++;
}

static void dfs(void){
  if(len>bestlen){ bestlen=len; memcpy(best,path,sizeof(int)*len); save(); }
  if(len+cnt_free<=bestlen) return;
  if(((++nodes)&1023)==0 && now()-T0>TLIM){ timedout=1; return; }
  int v = path[len-1];
  int cand[6], key[6], nc=0;
  for(int i=0;i<6;i++){
    int u=A[v][i];
    if(inp[u]||blk[u]!=1) continue;
    int s=0;
    for(int j=0;j<6;j++){ int w=A[u][j]; if(!inp[w] && blk[w]==0) s++; }
    cand[nc]=u; key[nc]=s*256 + (int)(xr()&255); nc++;
  }
  /* insertion sort by key ascending */
  for(int i=1;i<nc;i++){
    int ck=key[i], cu=cand[i], j=i-1;
    while(j>=0 && key[j]>ck){ key[j+1]=key[j]; cand[j+1]=cand[j]; j--; }
    key[j+1]=ck; cand[j+1]=cu;
  }
  for(int i=0;i<nc;i++){
    int u=cand[i];
    path[len++]=u; addv(u);
    dfs();
    undov(u); len--;
    if(timedout) return;
  }
}

static void greedy_random(void){
  /* build a path greedily from a random start with warnsdorff + noise */
  int s = (int)(xr()%N);
  len=0; path[len++]=s; addv(s);
  while(1){
    int v=path[len-1], cand[6], key[6], nc=0;
    for(int i=0;i<6;i++){
      int u=A[v][i];
      if(inp[u]||blk[u]!=1) continue;
      int sc=0;
      for(int j=0;j<6;j++){ int w=A[u][j]; if(!inp[w] && blk[w]==0) sc++; }
      cand[nc]=u; key[nc]=sc*256 + (int)(xr()&255); nc++;
    }
    if(!nc) break;
    int bi=0; for(int i=1;i<nc;i++) if(key[i]<key[bi]) bi=i;
    int u=cand[bi];
    path[len++]=u; addv(u);
  }
  if(len>bestlen){ bestlen=len; memcpy(best,path,sizeof(int)*len); save(); }
  for(int i=len-1;i>=0;i--) undov(path[i]);
  len=0;
}

int main(int argc, char**argv){
  TLIM = (argc>1)? atof(argv[1]) : 20.0;
  if(argc>2) rs = strtoull(argv[2],0,10)*2654435761ULL + 12345ULL;
  T0 = now();
  /* build graph */
  int dims[3]={D0,D1,D2};
  for(int x=0;x<D0;x++)for(int y=0;y<D1;y++)for(int z=0;z<D2;z++){
    int v = x*72 + y*9 + z;
    int c[3]={x,y,z}; int k=0;
    for(int d=0;d<3;d++){
      int p[3]={c[0],c[1],c[2]};
      p[d]=(p[d]+1)%dims[d];
      A[v][k++]=p[0]*72+p[1]*9+p[2];
      p[d]=c[d];
      p[d]=(p[d]+dims[d]-1)%dims[d];
      A[v][k++]=p[0]*72+p[1]*9+p[2];
    }
  }
  /* greedy restarts for initial bound */
  for(int i=0;i<2000 && now()-T0<TLIM*0.15;i++) greedy_random();
  fprintf(stderr,"greedy best %d\n",bestlen);
  /* DFS with restarts */
  int restart=0;
  while(now()-T0<TLIM){
    int s = (int)(xr()%N);
    /* random start order: try a random vertex */
    len=0; path[len++]=s; addv(s);
    dfs();
    undov(s); len=0;
    restart++;
    if(timedout) break;
  }
  fprintf(stderr,"restarts %d nodes %lld best %d time %.2f\n",restart,nodes,bestlen,now()-T0);
  save();
  printf("BEST %d\n",bestlen);
  return 0;
}
