#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int M,N,V;
static int nbr[200][4];
static unsigned char inpath[200], cnt[200];
static int stk[200];
static int bestLen=0, bestPath[200];
static int n0; /* number of non-path vertices with cnt==0 */
static long long nodes=0, nodecap=0;
static unsigned long long rngstate=88172645463325252ULL;
static clock_t t0; static double tl;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double nowsec(){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

static inline void push(int w){
  inpath[w]=1;
  if(cnt[w]==0) n0--;
  for(int k=0;k<4;k++){int u=nbr[w][k]; if(!inpath[u]){ if(cnt[u]==0) n0--; cnt[u]++; }}
}
static inline void pop(int w){
  for(int k=0;k<4;k++){int u=nbr[w][k]; if(!inpath[u]){ cnt[u]--; if(cnt[u]==0) n0++; }}
  if(cnt[w]==0) n0++;
  inpath[w]=0;
}

static int stopflag=0;
void dfs(int depth){
  if(depth>bestLen){ bestLen=depth; memcpy(bestPath,stk,depth*sizeof(int)); }
  if(nodes>nodecap){stopflag=1;return;}
  if(nowsec()>tl){stopflag=1;return;}
  int v=stk[depth-1];
  int cand[4],nc=0;
  for(int k=0;k<4;k++){int u=nbr[v][k]; if(!inpath[u]&&cnt[u]==1) cand[nc++]=u;}
  if(depth+n0+nc<=bestLen) return;
  for(int i=nc-1;i>0;i--){int j=rndn(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
  for(int i=0;i<nc;i++){
    nodes++;
    int w=cand[i];
    push(w); stk[depth]=w;
    dfs(depth+1);
    pop(w);
    if(stopflag) return;
  }
}

int main(int argc,char**argv){
  M=argc>1?atoi(argv[1]):7; N=argc>2?atoi(argv[2]):8;
  tl=argc>3?atof(argv[3]):10.0;
  if(argc>4) rngstate=strtoull(argv[4],0,10)|1;
  t0=clock();
  V=M*N;
  for(int x=0;x<M;x++)for(int y=0;y<N;y++){
    int v=x*N+y,k=0;
    nbr[v][k++]=((x+1)%M)*N+y; nbr[v][k++]=((x+M-1)%M)*N+y;
    nbr[v][k++]=x*N+(y+1)%N; nbr[v][k++]=x*N+(y+N-1)%N;
  }
  /* random restarts with node caps, then exhaustive-ish with growing caps */
  while(nowsec()<tl && bestLen<V){
    int s=rndn(V);
    memset(inpath,0,V); memset(cnt,0,V); n0=V;
    push(s); stk[0]=s;
    nodecap=nodes+ (long long)(2000+rndn(200000));
    stopflag=0;
    dfs(1);
  }
  printf("%dx%d best %d  nodes %lld time %.2f\n",M,N,bestLen,nodes,nowsec());
  return 0;
}
