#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXV 90
#define MAXL 90
#define MAXNL 16
#define COLLECT_CAP 6
#define MAXB 4000

static int M,N,NL,V,AXIS;
static int nbr[MAXV][4];
static unsigned char blocked[MAXV], inpath[MAXV], cnt[MAXV];
static int n0v;
static int stk[MAXL];
static int curBestLen, curBest[MAXL];
static long long nodes, nodecap;
static int stopped;
static unsigned long long rng=88172645463325252ULL;
static int pool[COLLECT_CAP][MAXL], poolLen[COLLECT_CAP], poolN;
static clock_t t0; static double tl;

static inline unsigned long long rnd(){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double nowsec(){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

static inline void push(int w){
  inpath[w]=1;
  if(cnt[w]==0) n0v--;
  for(int k=0;k<4;k++){int u=nbr[w][k]; if(!inpath[u]&&!blocked[u]){ if(cnt[u]==0) n0v--; cnt[u]++; }}
}
static inline void pop(int w){
  for(int k=0;k<4;k++){int u=nbr[w][k]; if(!inpath[u]&&!blocked[u]){ cnt[u]--; if(cnt[u]==0) n0v++; }}
  if(cnt[w]==0) n0v++;
  inpath[w]=0;
}
static void dfs(int depth){
  if(depth>curBestLen){ curBestLen=depth; memcpy(curBest,stk,depth*4); poolN=0; }
  if(depth==curBestLen && poolN<COLLECT_CAP){ memcpy(pool[poolN],stk,depth*4); poolLen[poolN]=depth; poolN++; }
  if(stopped) return;
  if(nodes>=nodecap){stopped=1;return;}
  int v=stk[depth-1];
  int cand[4],nc=0;
  for(int k=0;k<4;k++){int u=nbr[v][k]; if(!inpath[u]&&!blocked[u]&&cnt[u]==1) cand[nc++]=u;}
  if(depth+n0v+nc<curBestLen) return;
  for(int i=nc-1;i>0;i--){int j=rndn(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
  for(int i=0;i<nc;i++){
    nodes++;
    int w=cand[i];
    push(w); stk[depth]=w;
    dfs(depth+1);
    pop(w);
    if(stopped) return;
  }
}
static int solve(int s,long long cap){
  memset(inpath,0,V); memset(cnt,0,V);
  n0v=0; for(int u=0;u<V;u++) if(!blocked[u]) n0v++;
  curBestLen=0; poolN=0; nodes=0; nodecap=cap; stopped=0;
  stk[0]=s; push(s);
  dfs(1);
  return curBestLen;
}

typedef struct { int nlayers; int sum; int len[MAXNL]; int cells[MAXNL][MAXL]; } St;
static St beam[2000], nb[MAXB];
static int K=200;
static St bestSt; static int bestSum=0;

static void output(St*s,const char*path){
  FILE*f=fopen(path,"w");
  for(int z=0;z<s->nlayers;z++)for(int i=0;i<s->len[z];i++){
    int c=s->cells[z][i]; int a=c/N,b=c%N;
    int x,y,zz;
    if(AXIS==2){ x=a;y=b;zz=z; }
    else if(AXIS==1){ x=a;y=z;zz=b; }
    else { x=z;y=a;zz=b; }
    fprintf(f,"%d %d %d\n",x,y,zz);
  }
  fclose(f);
}
static int key(St*s,int scoremode){ return s->sum + (scoremode? (V+1-s->len[s->nlayers-1]) : 0); }

int main(int argc,char**argv){
  AXIS=argc>1?atoi(argv[1]):2;
  tl=argc>2?atof(argv[2]):10.0;
  K=argc>3?atoi(argv[3]):200;
  long long cap=argc>4?atoll(argv[4]):40000;
  if(argc>5) rng=strtoull(argv[5],0,10)|1;
  int scoremode=argc>6?atoi(argv[6]):1;
  t0=clock();
  if(AXIS==2){M=7;N=8;NL=9;} else if(AXIS==1){M=7;N=9;NL=8;} else {M=8;N=9;NL=7;}
  V=M*N;
  for(int x=0;x<M;x++)for(int y=0;y<N;y++){
    int v=x*N+y,k=0;
    nbr[v][k++]=((x+1)%M)*N+y; nbr[v][k++]=((x+M-1)%M)*N+y;
    nbr[v][k++]=x*N+(y+1)%N; nbr[v][k++]=x*N+(y+N-1)%N;
  }
  int nbcount=0;
  for(int i=0;i<K;i++){
    int s=rndn(V);
    memset(blocked,0,V);
    solve(s,cap);
    int pick=rndn(poolN);
    St*st=&nb[nbcount++];
    st->nlayers=1; st->len[0]=poolLen[pick]; memcpy(st->cells[0],pool[pick],poolLen[pick]*4);
    st->sum=poolLen[pick];
  }
  for(int i=0;i<nbcount;i++) beam[i]=nb[i];
  fprintf(stderr,"init beam %d t=%.2f\n",nbcount,nowsec());
  for(int z=1;z<NL;z++){
    int t2=0;
    for(int b=0;b<nbcount;b++){
      St*s=&beam[b];
      int start=s->cells[z-1][s->len[z-1]-1];
      memset(blocked,0,V);
      for(int i=0;i<s->len[z-1];i++) if(s->cells[z-1][i]!=start) blocked[s->cells[z-1][i]]=1;
      if(z==NL-1) for(int i=0;i<s->len[0];i++) blocked[s->cells[0][i]]=1;
      solve(start,cap);
      for(int p=0;p<poolN && t2<MAXB;p++){
        St*n=&nb[t2++];
        *n=*s; n->nlayers=z+1; n->len[z]=poolLen[p];
        memcpy(n->cells[z],pool[p],poolLen[p]*4);
        n->sum=s->sum+poolLen[p];
        if(n->nlayers==NL && n->sum>bestSum){bestSum=n->sum;bestSt=*n;}
      }
    }
    /* select top K */
    int keep=K<t2?K:t2;
    for(int i=0;i<keep;i++){
      int bi=i;
      for(int j=i+1;j<t2;j++) if(key(&nb[j],scoremode)>key(&nb[bi],scoremode)) bi=j;
      St t=nb[i];nb[i]=nb[bi];nb[bi]=t;
    }
    for(int i=0;i<keep;i++) beam[i]=nb[i];
    nbcount=keep;
    fprintf(stderr,"layer %d done beam %d bestSum %d t=%.2f\n",z,nbcount,bestSum,nowsec());
  }
  if(nbcount>0 && bestSum==0){
    /* best among complete */
    for(int i=0;i<nbcount;i++) if(nb[i].nlayers==NL && nb[i].sum>bestSum){bestSum=nb[i].sum;bestSt=nb[i];}
  }
  fprintf(stderr,"FINAL %d layers:",bestSum); for(int i=0;i<bestSt.nlayers;i++) fprintf(stderr," %d",bestSt.len[i]); fprintf(stderr,"\n");
  output(&bestSt,"/work/best3d.txt");
  printf("sum %d\n",bestSum);
  return 0;
}
