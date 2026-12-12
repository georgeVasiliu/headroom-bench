#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int adj[N][6];
static int P[2*N+16];
static int head, tail;
static unsigned char inpath[N];
static int bestP[N]; static int bestm;
static int g_order = 1; /* 1=asc free-deg first, 0=desc */
static int g_greedy = 20;
static const char* g_out;
static double g_lastwrite;
static void write_best(void){
  int i; FILE*f=fopen(g_out,"w");
  if(!f) return;
  for(i=0;i<bestm;i++){ int v=bestP[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY); fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
}

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static inline int idof(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build_graph(void){
  int x,y,z;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=idof(x,y,z),k=0;
    adj[v][k++]=idof((x+1)%NX,y,z);
    adj[v][k++]=idof((x+NX-1)%NX,y,z);
    adj[v][k++]=idof(x,(y+1)%NY,z);
    adj[v][k++]=idof(x,(y+NY-1)%NY,z);
    adj[v][k++]=idof(x,y,(z+1)%NZ);
    adj[v][k++]=idof(x,y,(z+NZ-1)%NZ);
  }
}
static inline int pnb(int v){ int c=0,i; for(i=0;i<6;i++) if(inpath[adj[v][i]]) c++; return c; }
static inline void add_back(int w){ P[tail]=w; tail++; inpath[w]=1; }
static inline void rem_back(void){ tail--; inpath[P[tail]]=0; }
static void clear_path(void){ int i; for(i=0;i<N;i++) inpath[i]=0; head=N; tail=N; }
static void reverse_path(void){ int i,j; for(i=head,j=tail-1;i<j;i++,j--){ int t=P[i];P[i]=P[j];P[j]=t; } }
static void save_best(void){ int i,m=tail-head; if(m>bestm){ bestm=m; for(i=0;i<m;i++) bestP[i]=P[head+i]; write_best(); } }
static int snapP[N], snapm;
static void snapshot(void){ int i,m=tail-head; snapm=m; for(i=0;i<m;i++) snapP[i]=P[head+i]; }
static void restore(void){ int i; clear_path(); for(i=0;i<snapm;i++) add_back(snapP[i]); }

static int dfs_best, dfs_curseq[256], dfs_bestseq[256];
static long dfs_nodes, dfs_cap;
static void dfs_ext(int d){
  if(d>dfs_best){ dfs_best=d; memcpy(dfs_bestseq,dfs_curseq,sizeof(int)*d); }
  if(dfs_nodes++>dfs_cap) return;
  int u=P[tail-1], cand[6], sc[6], nc=0, i, j;
  for(i=0;i<6;i++){
    int w=adj[u][i];
    if(!inpath[w] && pnb(w)==1){
      int c=0;
      for(j=0;j<6;j++){ int t=adj[w][j]; if(!inpath[t]) c++; }
      cand[nc]=w; sc[nc]=c*8+rndi(8); nc++;
    }
  }
  for(i=1;i<nc;i++){ int cw=cand[i],cs=sc[i]; j=i-1;
    while(j>=0 && (g_order? (sc[j]>cs) : (sc[j]<cs))){ cand[j+1]=cand[j]; sc[j+1]=sc[j]; j--; }
    cand[j+1]=cw; sc[j+1]=cs; }
  for(i=0;i<nc;i++){
    add_back(cand[i]); dfs_curseq[d]=cand[i];
    dfs_ext(d+1);
    rem_back();
    if(dfs_nodes>dfs_cap) return;
  }
}
static void apply_dfs(void){ int i; for(i=0;i<dfs_best;i++) add_back(dfs_bestseq[i]); }
static void polish(long cap, int rounds){
  int r,e;
  for(r=0;r<rounds;r++){
    int improved=0;
    for(e=0;e<2;e++){
      int before=tail-head;
      dfs_cap=cap; dfs_best=0; dfs_nodes=0; dfs_ext(0);
      if(dfs_best>0) apply_dfs();
      if(tail-head>before) improved=1;
      if(e==0) reverse_path();
    }
    if(!improved) break;
  }
}
static void grow_back(int noise){
  for(;;){
    int u=P[tail-1], cand[6], sc[6], nc=0, i, j;
    for(i=0;i<6;i++){
      int w=adj[u][i];
      if(!inpath[w] && pnb(w)==1){
        int c=0;
        for(j=0;j<6;j++){ int t=adj[w][j]; if(!inpath[t]) c++; }
        cand[nc]=w; sc[nc]=c*4+rndi(noise?noise:1); nc++;
      }
    }
    if(!nc) return;
    int bi=0;
    for(i=1;i<nc;i++) if(sc[i]<sc[bi]) bi=i;
    add_back(cand[bi]);
  }
}
/* repair after removal: G randomized greedy restarts, then DFS on best */
static void repair(int G, long cap){
  int base=tail-head, bestlen=base, i;
  int bestseq[N]; int bl=0;
  /* first: current greedy completion */
  grow_back(3);
  if(tail-head>bestlen){ bestlen=tail-head; }
  for(i=0;i<G;i++){
    int keep=tail-head;
    /* reset to base state */
    while(tail-head>base) rem_back();
    grow_back(4);
    if(tail-head>bestlen){ bestlen=tail-head; }
  }
  while(tail-head>base) rem_back();
  dfs_cap=cap; dfs_best=0; dfs_nodes=0; dfs_ext(0);
  if(dfs_best>0) apply_dfs();
  polish(cap/3>200?cap/3:200, 4);
  if(tail-head<bestlen){
    /* greedy result was better: redo the best greedy? (approx) */
  }
}


static inline int isadj(int a,int b){ int i; for(i=0;i<6;i++) if(adj[a][i]==b) return 1; return 0; }
static int mb_best, mb_seq[256], mb_cur[256], mb_target, mb_allow;
static long mb_nodes, mb_cap; static int mb_depthlim;
static void mbdfs(int d){
  int u=P[tail-1];
  if(d>0 && d>mb_best && isadj(u,mb_target) && pnb(mb_target)==mb_allow){
    mb_best=d; memcpy(mb_seq,mb_cur,sizeof(int)*d);
  }
  if(d>=mb_depthlim) return;
  if(mb_nodes++>mb_cap) return;
  int i;
  for(i=0;i<6;i++){
    int w=adj[u][i];
    if(!inpath[w] && pnb(w)==1){
      add_back(w); mb_cur[d]=w;
      mbdfs(d+1);
      rem_back();
      if(mb_nodes>mb_cap) return;
    }
  }
}
static int tmpP[N], bArr[N];
/* remove segment of length L starting at position i, reconnect via DFS. returns gain (>=0) or -1 (restored) */
static int midmove(int L, long cap){
  int m=tail-head;
  if(m<10) return -1;
  int i=1+rndi(m-3);
  if(i+L>m-1) L=m-1-i;
  if(L<1) return -1;
  int j=i+L-1;
  int k;
  for(k=0;k<m;k++) tmpP[k]=P[head+k];
  clear_path();
  for(k=0;k<i;k++) add_back(tmpP[k]);
  int nb=m-1-j;
  for(k=0;k<nb;k++){ bArr[k]=tmpP[j+1+k]; inpath[bArr[k]]=1; }
  mb_target=bArr[0];
  mb_allow = (nb>=2)?1:0;
  mb_nodes=0; mb_cap=cap; int bd=-1, bseq[256], dm;
  for(dm=L; dm<=L+5; dm++){
    mb_best=0; mb_depthlim=dm; mbdfs(0);
    if(mb_best>bd){ bd=mb_best; memcpy(bseq,mb_seq,sizeof(int)*mb_best); }
    else if(mb_best==0 && dm>L) break;
    if(mb_nodes>mb_cap) break;
  }
  if(bd>=L){
    for(k=0;k<bd;k++) add_back(bseq[k]);
    for(k=0;k<nb;k++){ P[tail++]=bArr[k]; }
    return bd-L;
  }
  restore();
  return -1;
}
int main(int argc,char**argv){
  double tlim=atof(argv[1]); rs=strtoull(argv[2],0,10)*2654435761ULL+12345; if(!rs) rs=1;
  const char*out=argv[3];
  int capmul=atoi(argv[4]); int kden=atoi(argv[5]); g_order=atoi(argv[6]); g_greedy=atoi(argv[7]);
  build_graph(); head=N; tail=N; bestm=0;
  g_out=out; g_lastwrite=0;
  if(argc>8){
    FILE*fi=fopen(argv[8],"r"); int a,b,c;
    if(fi){ clear_path();
      while(fscanf(fi,"%d %d %d",&a,&b,&c)==3){ int v=idof(a,b,c); if(!inpath[v]) add_back(v); }
      fclose(fi);
      if(tail-head>3){ bestm=tail-head; int i; for(i=0;i<bestm;i++) bestP[i]=P[head+i]; }
      clear_path();
    }
  }
  double t0=now(); long iters=0, restarts=0;
  clear_path(); add_back(rndi(N)); grow_back(3);
  while(now()-t0<tlim){
    if(bestm>0){ /* restart from best + kick */
      clear_path();
      int i; for(i=0;i<bestm;i++) add_back(bestP[i]);
      if(rndi(2)) reverse_path();
      int kf = (argc>9)?atoi(argv[9]):4;
      int k=bestm/kf+rndi(bestm/(kf>1?kf-1:1)+1);
      if(k>bestm-4) k=bestm-4;
      for(i=0;i<k;i++) rem_back();
      repair(5,500);
    } else {
      clear_path(); add_back(rndi(N)); grow_back(3);
    }
    save_best();
    long stall=0;
    while(stall<400 && now()-t0<tlim){
      iters++; if((iters&255)==0) save_best();
      snapshot();
      int m=tail-head; if(m<6) break;
      if(rndi(2)){
        int L=1+rndi(3);
        if(rndi(6)==0) L=1+rndi(12);
        int g=midmove(L, 400+rndi(capmul));
        if(g>0){ stall=0; if(tail-head>bestm) save_best(); }
        else if(g==0){ if(rndi(3)==0) stall++; else restore(); }
        else { stall++; }
        continue;
      }
      if(rndi(2)) reverse_path();
      int kmax=m-4; if(kmax>kden) kmax=kden; if(kmax<1) kmax=1;
      int k=1+rndi(kmax);
      if(rndi(6)==0) k=1+rndi(m-4);
      int i; for(i=0;i<k;i++) rem_back();
      if(k>10) repair(g_greedy, 300+rndi(capmul)); else { dfs_cap=200+rndi(capmul); dfs_best=0; dfs_nodes=0; dfs_ext(0); if(dfs_best>0) apply_dfs(); polish(300,3); }
      int nl=tail-head;
      if(nl>m){ stall=0; if(nl>bestm) save_best(); }
      else if(nl==m){ if(rndi(3)==0) stall++; }
      else if(nl==m-1 && rndi(4)==0){ stall++; }
      else { stall++; restore(); }
    }
    restarts++;
  }
  save_best();
  FILE*f=fopen(out,"w"); int i;
  for(i=0;i<bestm;i++){ int v=bestP[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY); fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
  fprintf(stderr,"best=%d restarts=%ld iters=%ld\n",bestm,restarts,iters);
  return 0;
}
