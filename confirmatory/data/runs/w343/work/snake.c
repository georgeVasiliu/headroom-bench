#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nb[N][6];
static int posA[N];
static int pathA[N];
static int inpath[N];
static int adjcnt[N];
static int m;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static inline int IDX(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build(void){
  int x,y,z,k;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=IDX(x,y,z); k=0;
    nb[v][k++]=IDX((x+1)%NX,y,z);
    nb[v][k++]=IDX((x+NX-1)%NX,y,z);
    nb[v][k++]=IDX(x,(y+1)%NY,z);
    nb[v][k++]=IDX(x,(y+NY-1)%NY,z);
    nb[v][k++]=IDX(x,y,(z+1)%NZ);
    nb[v][k++]=IDX(x,y,(z+NZ-1)%NZ);
  }
}

static inline void add_vertex(int v){
  pathA[m]=v; posA[v]=m; m++; inpath[v]=1;
  int i; for(i=0;i<6;i++) adjcnt[nb[v][i]]++;
}
static inline void pop_vertex(void){
  int v=pathA[--m];
  inpath[v]=0; posA[v]=-1;
  int i; for(i=0;i<6;i++) adjcnt[nb[v][i]]--;
}

static void reverse_path(void){
  int i;
  for(i=0;i<m;i++) posA[pathA[i]]=m-1-i;
  for(i=0;i<m/2;i++){ int t=pathA[i]; pathA[i]=pathA[m-1-i]; pathA[m-1-i]=t; }
}

/* ---- randomized greedy extension of the tail ---- */
static int try_extend(int warnsdorff){
  int added=0;
  for(;;){
    int e=pathA[m-1];
    int cand[6],nc=0,i;
    for(i=0;i<6;i++){ int v=nb[e][i]; if(!inpath[v] && adjcnt[v]==1) cand[nc++]=v; }
    if(!nc) break;
    int pick;
    if(!warnsdorff || nc==1) pick=cand[rndi(nc)];
    else{
      int bestc=cand[0],bestscore=99,j;
      for(j=0;j<nc;j++){
        int v=cand[j],sc=0;
        for(i=0;i<6;i++){ int u=nb[v][i]; if(!inpath[u] && adjcnt[u]==1) sc++; }
        if(sc<bestscore || (sc==bestscore && (rnd()&1))){ bestscore=sc; bestc=v; }
      }
      pick=bestc;
    }
    add_vertex(pick); added++;
  }
  return added;
}

/* ---- depth-limited randomized DFS recreate ---- */
static int bestExtLen, extNodes, nodeBudget;
static int curStack[N], bestExtStack[N];
static int depthCur;

static void dfs(void){
  if(depthCur>bestExtLen){
    bestExtLen=depthCur;
    memcpy(bestExtStack,curStack,depthCur*sizeof(int));
  }
  if(extNodes++>=nodeBudget) return;
  int e=pathA[m-1];
  int cand[6],nc=0,i,j;
  for(i=0;i<6;i++){ int v=nb[e][i]; if(!inpath[v] && adjcnt[v]==1) cand[nc++]=v; }
  if(!nc) return;
  /* random shuffle */
  for(i=nc-1;i>0;i--){ j=rndi(i+1); int t=cand[i]; cand[i]=cand[j]; cand[j]=t; }
  for(i=0;i<nc;i++){
    add_vertex(cand[i]); curStack[depthCur++]=cand[i];
    dfs();
    depthCur--; pop_vertex();
    if(extNodes>=nodeBudget) break;
  }
}

static int bestLen=0, bestPathA[N];

static void save_best(void){
  if(m>bestLen){ bestLen=m; memcpy(bestPathA,pathA,m*sizeof(int)); }
}

static void greedy_init(void){
  int v=rndi(N);
  while(m>0) pop_vertex();
  add_vertex(v);
  try_extend(rnd()&1);
  /* maybe try from other end too */
  reverse_path();
  try_extend(rnd()&1);
  if(rnd()&1) reverse_path();
}

int main(int argc,char**argv){
  build();
  long long iters = argc>1? atoll(argv[1]) : 2000000;
  unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 12345;
  nodeBudget = argc>3? atoi(argv[3]) : 200;
  int Lmax = argc>4? atoi(argv[4]) : 10;
  double T = argc>5? atof(argv[5]) : 0.9;
  const char* out = argc>6? argv[6] : "best.txt";
  rs = seed*2654435761ULL+1234567ULL; if(!rs) rs=1;
  int i;
  for(i=0;i<N;i++){ posA[i]=-1; inpath[i]=0; adjcnt[i]=0; }
  m=0;
  greedy_init();
  save_best();
  long long it, restartEvery=200000;
  for(it=0; it<iters; it++){
    if(it>0 && it%restartEvery==0){
      /* perturb / restart */
      greedy_init();
      save_best();
    }
    if(rnd()&1) reverse_path();
    int L = 1 + rndi(Lmax);
    if(L>=m){ continue; }
    int removed[512];
    int oldm=m;
    for(i=0;i<L;i++){ removed[i]=pathA[m-1]; pop_vertex(); }
    bestExtLen=0; extNodes=0; depthCur=0;
    dfs();
    for(i=0;i<bestExtLen;i++) add_vertex(bestExtStack[i]);
    int newm=m;
    save_best();
    int delta=newm-oldm;
    int accept = (delta>=0) || (rndd() < exp((double)delta/T));
    if(!accept){
      for(i=0;i<bestExtLen;i++) pop_vertex();
      for(i=L-1;i>=0;i--) add_vertex(removed[i]);
    }
    if((it&0xFFFFF)==0 && it>0){
      fprintf(stderr,"it=%lld best=%d cur=%d\n",it,bestLen,m);
    }
  }
  FILE*f=fopen(out,"w");
  for(i=0;i<bestLen;i++){
    int v=bestPathA[i];
    int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
  printf("BEST %d\n",bestLen);
  return 0;
}
