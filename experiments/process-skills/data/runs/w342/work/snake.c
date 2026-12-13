#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nbr[N][6];
static unsigned char inpath[N];
static unsigned char cnt[N];
static int stk[N+8];
static int bestLen=0, bestPath[N];
static unsigned long long rngstate;
static double tlimit;
static clock_t t0;

static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rndn(int n){ return (int)(rnd()% (unsigned long long)n); }
static inline double nowsec(){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}

void init_nbr(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z), k=0;
    nbr[v][k++]=idx((x+1)%NX,y,z); nbr[v][k++]=idx((x+NX-1)%NX,y,z);
    nbr[v][k++]=idx(x,(y+1)%NY,z); nbr[v][k++]=idx(x,(y+NY-1)%NY,z);
    nbr[v][k++]=idx(x,y,(z+1)%NZ); nbr[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}

void save_best(){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestLen;i++){
    int v=bestPath[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static inline void push(int w){
  inpath[w]=1;
  for(int k=0;k<6;k++){int u=nbr[w][k]; if(!inpath[u]) cnt[u]++;}
}
static inline void pop(int w){
  inpath[w]=0;
  for(int k=0;k<6;k++){int u=nbr[w][k]; if(!inpath[u]) cnt[u]--;}
}

void load_prefix(int *path,int L){
  memset(inpath,0,N); memset(cnt,0,N);
  for(int i=0;i<L;i++) inpath[path[i]]=1;
  for(int i=0;i<L;i++){int v=path[i]; for(int k=0;k<6;k++){int u=nbr[v][k]; if(!inpath[u]) cnt[u]++;}}
  memcpy(stk,path,L*sizeof(int));
}

long long nodes=0, nodelimit=0;

void dfs(int depth){
  if(depth>bestLen){
    bestLen=depth; memcpy(bestPath,stk,depth*sizeof(int));
    save_best();
    fprintf(stderr,"len %d at %.2f\n",bestLen,nowsec());
  }
  int v=stk[depth-1];
  int cand[6],nc=0;
  for(int k=0;k<6;k++){int u=nbr[v][k]; if(!inpath[u]&&cnt[u]==1) cand[nc++]=u;}
  for(int i=nc-1;i>0;i--){int j=rndn(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t;}
  for(int i=0;i<nc;i++){
    if(nodes>=nodelimit) return;
    nodes++;
    int w=cand[i];
    push(w); stk[depth]=w;
    dfs(depth+1);
    pop(w);
    if(nodes>=nodelimit) return;
  }
}

int main(int argc,char**argv){
  int secs = argc>1?atoi(argv[1]):10;
  rngstate = argc>2?strtoull(argv[2],0,10):12345;
  if(!rngstate) rngstate=1;
  t0=clock();
  tlimit=secs;
  init_nbr();
  // initial: greedy random start to get a baseline
  bestLen=0;
  // random start DFS restarts to get initial solution
  while(nowsec()<tlimit*0.05){
    int s=rndn(N);
    memset(inpath,0,N); memset(cnt,0,N);
    push(s); stk[0]=s;
    nodelimit = nodes + 20000;
    dfs(1);
  }
  fprintf(stderr,"initial best %d\n",bestLen);
  // ILS: truncate best and DFS
  while(nowsec()<tlimit){
    if(bestLen==0){ int s=rndn(N); load_prefix(&s,0); }
    int L=bestLen;
    int rev = rnd()&1;
    int tmp[N];
    if(rev){ for(int i=0;i<L;i++) tmp[i]=bestPath[L-1-i]; } else memcpy(tmp,bestPath,L*sizeof(int));
    int k = 1 + rndn(1 + (L>40?40:L-1));
    int keep = L-k;
    if(keep<1) keep=1;
    load_prefix(tmp,keep);
    nodes=0;
    nodelimit = 20000 + rndn(200000);
    dfs(keep);
  }
  fprintf(stderr,"final best %d\n",bestLen);
  save_best();
  return 0;
}
