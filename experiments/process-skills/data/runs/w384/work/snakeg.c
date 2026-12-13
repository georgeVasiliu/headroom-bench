#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 2048
static int D[3], ND;
static int N, DEG;
static int adj[MAXN][6];
static int P[2*MAXN+16];
static int head, tail;
static unsigned char inpath[MAXN];
static int bestP[MAXN]; static int bestm;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static void build_graph(void){
  int idx[3], c, d, k;
  for(c=0;c<N;c++){
    int t=c;
    for(d=2;d>=0;d--){ idx[d]=t%D[d]; t/=D[d]; }
    k=0;
    for(d=0;d<3;d++){
      if(D[d]<3) continue;
      int s;
      for(s=1;s>=-1;s-=2){
        int j=idx[d];
        int nv=c+(s)*((d==2)?1:((d==1)?D[2]:D[1]*D[2]));
        j=(idx[d]+s+D[d])%D[d];
        nv=c+(j-idx[d])*((d==2)?1:((d==1)?D[2]:D[1]*D[2]));
        adj[c][k++]=nv;
      }
    }
    DEG=k;
  }
}
static inline int pnb(int v){ int c=0,i; for(i=0;i<DEG;i++) if(inpath[adj[v][i]]) c++; return c; }
static inline void add_back(int w){ P[tail]=w; tail++; inpath[w]=1; }
static inline void rem_back(void){ tail--; inpath[P[tail]]=0; }
static void clear_path(void){ int i; for(i=head;i<tail;i++) inpath[P[i]]=0; head=N; tail=N; }
static void reverse_path(void){ int i,j; for(i=head,j=tail-1;i<j;i++,j--){ int t=P[i];P[i]=P[j];P[j]=t; } }
static void save_best(void){ int i,m=tail-head; if(m>bestm){ bestm=m; for(i=0;i<m;i++) bestP[i]=P[head+i]; } }
static int snapP[MAXN], snapm;
static void snapshot(void){ int i,m=tail-head; snapm=m; for(i=0;i<m;i++) snapP[i]=P[head+i]; }
static void restore(void){ int i; clear_path(); for(i=0;i<snapm;i++) add_back(snapP[i]); }

static int dfs_best, dfs_curseq[256], dfs_bestseq[256];
static long dfs_nodes, dfs_cap;
static void dfs_ext(int d){
  if(d>dfs_best){ dfs_best=d; memcpy(dfs_bestseq,dfs_curseq,sizeof(int)*d); }
  if(dfs_nodes++>dfs_cap) return;
  int u=P[tail-1], cand[6], sc[6], nc=0, i, j;
  for(i=0;i<DEG;i++){
    int w=adj[u][i];
    if(!inpath[w] && pnb(w)==1){
      int c=0;
      for(j=0;j<DEG;j++){ int t=adj[w][j]; if(!inpath[t]) c++; }
      cand[nc]=w; sc[nc]=c*8+rndi(8); nc++;
    }
  }
  for(i=1;i<nc;i++){ int cw=cand[i],cs=sc[i]; j=i-1;
    while(j>=0 && sc[j]>cs){ cand[j+1]=cand[j]; sc[j+1]=sc[j]; j--; }
    cand[j+1]=cw; sc[j+1]=cs; }
  for(i=0;i<nc;i++){
    add_back(cand[i]); dfs_curseq[d]=cand[i];
    dfs_ext(d+1);
    rem_back();
    if(dfs_nodes>dfs_cap) return;
  }
}
static void apply_dfs(void){ int i; for(i=0;i<dfs_best;i++) add_back(dfs_bestseq[i]); }
static void grow_back(int noise){
  for(;;){
    int u=P[tail-1], cand[6], sc[6], nc=0, i, j;
    for(i=0;i<DEG;i++){
      int w=adj[u][i];
      if(!inpath[w] && pnb(w)==1){
        int c=0;
        for(j=0;j<DEG;j++){ int t=adj[w][j]; if(!inpath[t]) c++; }
        cand[nc]=w; sc[nc]=c*4+rndi(noise?noise:1); nc++;
      }
    }
    if(!nc) return;
    int bi=0;
    for(i=1;i<nc;i++) if(sc[i]<sc[bi]) bi=i;
    add_back(cand[bi]);
  }
}

int main(int argc,char**argv){
  D[0]=atoi(argv[1]); D[1]=atoi(argv[2]); D[2]=atoi(argv[3]);
  double tlim=atof(argv[4]); rs=strtoull(argv[5],0,10)*2654435761ULL+12345; if(!rs) rs=1;
  int capmul=atoi(argv[6]), kden=atoi(argv[7]);
  N=D[0]*D[1]*D[2]; build_graph();
  head=N; tail=N; bestm=0;
  double t0=now(); long iters=0, restarts=0;
  while(now()-t0<tlim){
    clear_path(); add_back(rndi(N)); grow_back(3);
    int i;
    for(i=0;i<30;i++){
      int cur=tail-head;
      dfs_cap=200+rndi(800); dfs_best=0; dfs_nodes=0; dfs_ext(0);
      if(dfs_best>0) apply_dfs();
      if(tail-head>cur) i=0;
      if(now()-t0>tlim) break;
    }
    save_best();
    long stall=0;
    while(stall<300 && now()-t0<tlim){
      iters++; if((iters&255)==0) save_best();
      snapshot();
      int m=tail-head; if(m<6) break;
      if(rndi(2)) reverse_path();
      int kmax=m-4; if(kmax>kden) kmax=kden; if(kmax<1) kmax=1;
      int k=1+rndi(kmax);
      if(rndi(8)==0) k=1+rndi(m-4);
      for(i=0;i<k;i++) rem_back();
      dfs_cap=200+rndi(capmul); dfs_best=0; dfs_nodes=0; dfs_ext(0);
      if(dfs_best>0) apply_dfs();
      int nl=tail-head;
      if(nl>m){ stall=0; if(nl>bestm) save_best(); }
      else if(nl==m){ if(rndi(3)==0) stall++; }
      else if(nl==m-1 && rndi(4)==0){ stall++; }
      else { stall++; restore(); }
    }
    restarts++; save_best();
  }
  save_best();
  int i;
  FILE*f=fopen("gout.txt","w");
  for(i=0;i<bestm;i++){
    int v=bestP[i], t=v, d; int c[3];
    for(d=2;d>=0;d--){ c[d]=t%D[d]; t/=D[d]; }
    fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);
  }
  fclose(f);
  fprintf(stderr,"best=%d restarts=%ld iters=%ld\n",bestm,restarts,iters);
  return 0;
}
