#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 25000

static int shp[8][7][2]; static int nsh=0;
static int pc[MAXP][7]; static int npl=0;
static int cstart[NC+1]; static int *clist=NULL;

static int occ[NC];           /* -1 free else piece index */
static int plof[400];         /* placement of piece */
static int npc=0;
static int bestocc[NC]; static int bestpl[400]; static int bestn=0;

static unsigned long rngs=88172645463325252UL;
static inline unsigned long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long)n); }

static void add_shape(int c[7][2]){
  /* normalize */
  int mx=99,my=99,i,j;
  for(i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
  for(i=0;i<7;i++){ c[i][0]-=mx; c[i][1]-=my; }
  /* sort */
  for(i=0;i<7;i++)for(j=i+1;j<7;j++){
    if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){
      int t=c[i][0];c[i][0]=c[j][0];c[j][0]=t; t=c[i][1];c[i][1]=c[j][1];c[j][1]=t;}
  }
  for(i=0;i<nsh;i++){ int same=1; for(j=0;j<7;j++) if(shp[i][j][0]!=c[j][0]||shp[i][j][1]!=c[j][1]) same=0;
    if(same) return; }
  for(j=0;j<7;j++){ shp[nsh][j][0]=c[j][0]; shp[nsh][j][1]=c[j][1]; }
  nsh++;
}

static void gen_shapes(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2],t[7][2],i,k;
  memcpy(cur,base,sizeof(cur));
  for(k=0;k<4;k++){
    /* rotate */
    for(i=0;i<7;i++){ t[i][0]=cur[i][1]; t[i][1]=-cur[i][0]; }
    memcpy(cur,t,sizeof(cur));
    add_shape(cur);
    for(i=0;i<7;i++){ t[i][0]=-cur[i][0]; t[i][1]=cur[i][1]; }
    add_shape(t);
  }
}

static void gen_places(){
  int s,i,dx,dy,w,h;
  for(s=0;s<nsh;s++){
    w=0;h=0;
    for(i=0;i<7;i++){ if(shp[s][i][0]>w)w=shp[s][i][0]; if(shp[s][i][1]>h)h=shp[s][i][1]; }
    for(dy=0;dy+h<N;dy++)for(dx=0;dx+w<N;dx++){
      for(i=0;i<7;i++) pc[npl][i]=(dy+shp[s][i][1])*N+(dx+shp[s][i][0]);
      npl++;
    }
  }
  /* CSR */
  memset(cstart,0,sizeof(cstart));
  for(i=0;i<npl;i++)for(s=0;s<7;s++) cstart[pc[i][s]+1]++;
  for(i=0;i<NC;i++) cstart[i+1]+=cstart[i];
  clist=malloc(sizeof(int)*cstart[NC]);
  { int *fill=malloc(sizeof(int)*NC); memcpy(fill,cstart,sizeof(int)*NC);
    for(i=0;i<npl;i++)for(s=0;s<7;s++) clist[fill[pc[i][s]]++]=i; free(fill); }
}

static inline void put(int p){
  int i; plof[npc]=p; for(i=0;i<7;i++) occ[pc[p][i]]=npc; npc++;
}
static inline void unput_last(){
  int p,i; npc--; p=plof[npc]; for(i=0;i<7;i++) occ[pc[p][i]]=-1;
}

static int freels[NC];
static int nfree;

static void build_free(){ nfree=0; for(int i=0;i<NC;i++) if(occ[i]<0) freels[nfree++]=i; }

/* greedy fill using current free cells (all cells with occ<0) */
static int greedy_fill(int *order,int n,int maxit){
  int placed=0;
  for(int idx=0;idx<n;idx++){
    int c=order[idx]; if(occ[c]>=0) continue;
    int a=cstart[c], b=cstart[c+1]; int nb=b-a;
    if(nb<=0) continue;
    int st=rndi(nb);
    for(int k=0;k<nb;k++){
      int pi=clist[a+((st+k)%nb)];
      int ok=1;
      for(int s=0;s<7;s++) if(occ[pc[pi][s]]>=0){ ok=0; break; }
      if(ok){ put(pi); placed++; break; }
    }
  }
  return placed;
}

/* exact DFS fill of free region; returns max pieces added, fills in state */
static int dfsBest; static int dfsSel[400]; static int dfsSelN;
static int dfsCur[400]; static int dfsCurN;
static long nodes;
static int dfs_limit;
static int freecnt[NC]; /* not used */

static void dfs(int remaining){
  if(nodes++>dfs_limit) return;
  if(dfsCurN>dfsBest){ dfsBest=dfsCurN; memcpy(dfsSel,dfsCur,sizeof(int)*dfsCurN); dfsSelN=dfsCurN; }
  if(dfsCurN + remaining/7 <= dfsBest) return;
  if(remaining<=0) return;
  int c=-1;
  for(int i=0;i<NC;i++) if(occ[i]<0){ c=i; break; }
  if(c<0) return;
  /* placements covering c that fit */
  for(int k=cstart[c];k<cstart[c+1];k++){
    int pi=clist[k]; int ok=1;
    for(int s=0;s<7;s++) if(occ[pc[pi][s]]>=0){ ok=0; break; }
    if(!ok) continue;
    for(int s=0;s<7;s++) occ[pc[pi][s]]=npc; /* mark */
    int myn=npc; npc++; dfsCur[dfsCurN++]=pi;
    dfs(remaining-7);
    dfsCurN--; npc=myn;
    for(int s=0;s<7;s++) occ[pc[pi][s]]=-1;
    if(nodes>dfs_limit) return;
  }
}

int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):60.0;
  if(argc>2) rngs = (unsigned long)atol(argv[2])*2654435761UL+12345UL;
  gen_shapes(); gen_places();
  fprintf(stderr,"shapes %d places %d\n",nsh,npl);
  memset(occ,-1,sizeof(occ));
  /* initial greedy whole board */
  build_free();
  int *ord=malloc(sizeof(int)*NC);
  memcpy(ord,freels,sizeof(int)*NC);
  greedy_fill(ord,NC,1000);
  bestn=npc; memcpy(bestocc,occ,sizeof(occ)); memcpy(bestpl,plof,sizeof(int)*npc);
  fprintf(stderr,"init %d\n",bestn);
  clock_t t0=clock();
  long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
    iters++;
    /* choose window */
    int w,h,x0,y0;
    int r=rndi(100);
    if(r<80){ w=3+rndi(6); h=3+rndi(6); }
    else if(r<95){ w=8+rndi(6); h=8+rndi(6); }
    else { w=12+rndi(10); h=12+rndi(10); }
    if(w>N)w=N; if(h>N)h=N;
    x0=rndi(N-w+1); y0=rndi(N-h+1);
    /* remove pieces intersecting window */
    static int rem[200]; int nrem=0;
    static char seen[400];
    memset(seen,0,sizeof(seen));
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){
      int c=y*N+x; int p=occ[c];
      if(p>=0 && !seen[p]){ seen[p]=1; rem[nrem++]=p; }
    }
    /* remove: sort desc and unput until reached */
    int keep[400],nk=0;
    /* easiest: rebuild by removing pieces then re-adding others */
    static int savepl[400]; int saven=npc;
    memcpy(savepl,plof,sizeof(int)*npc);
    /* remove all */
    for(int i=0;i<NC;i++) occ[i]=-1; npc=0;
    for(int i=0;i<saven;i++){ if(!seen[i]) { plof[npc]=savepl[i]; for(int s=0;s<7;s++) occ[pc[savepl[i]][s]]=npc; npc++; } }
    int base_n=npc;
    build_free();
    int bestlocal=0; static int beststate[NC]; static int bestpllocal[400]; int bestnlocal=0;
    /* attempts */
    int natt = nfree<=70?4:10;
    for(int a=0;a<natt;a++){
      memcpy(occ,occ,sizeof(occ)); /* noop */
      /* save base state */
      static int bocc[NC]; static int bpl[400]; int bn;
      memcpy(bocc,occ,sizeof(occ)); bn=npc; memcpy(bpl,plof,sizeof(int)*bn);
      build_free();
      int *o=malloc(sizeof(int)*nfree); memcpy(o,freels,sizeof(int)*nfree);
      greedy_fill(o,nfree,1000);
      free(o);
      int gain=npc-bn;
      if(gain>bestlocal || (gain==bestlocal && rndi(2))){
        bestlocal=gain; bestnlocal=npc; memcpy(beststate,occ,sizeof(occ)); memcpy(bestpllocal,plof,sizeof(int)*npc);
      }
      /* restore base */
      memcpy(occ,bocc,sizeof(occ)); npc=bn; memcpy(plof,bpl,sizeof(int)*bn);
    }
    /* exact dfs if small */
    if(nfree<=64){
      dfs_limit = nfree<=40?400000:40000;
      dfsBest=0; dfsSelN=0; dfsCurN=0; nodes=0;
      /* keep current best placement state */
      static int bocc[NC]; static int bpl[400]; int bn;
      memcpy(bocc,occ,sizeof(occ)); bn=npc; memcpy(bpl,plof,sizeof(int)*bn);
      dfs(nfree);
      if(dfsBest>bestlocal){
        /* apply dfsSel to base state */
        memcpy(occ,bocc,sizeof(occ)); npc=bn; memcpy(plof,bpl,sizeof(int)*bn);
        for(int i=0;i<dfsSelN;i++) put(dfsSel[i]);
        bestlocal=dfsBest; bestnlocal=npc; memcpy(beststate,occ,sizeof(occ)); memcpy(bestpllocal,plof,sizeof(int)*npc);
      }
      memcpy(occ,bocc,sizeof(occ)); npc=bn; memcpy(plof,bpl,sizeof(int)*bn);
    }
    /* apply best */
    memcpy(occ,beststate,sizeof(occ)); npc=bestnlocal; memcpy(plof,bestpllocal,sizeof(int)*npc);
    if(npc>bestn){
      bestn=npc; memcpy(bestocc,occ,sizeof(occ)); memcpy(bestpl,plof,sizeof(int)*npc);
      fprintf(stderr,"iter %ld best %d\n",iters,bestn);
      /* write solution */
      FILE*f=fopen("/work/w/best.txt","w");
      for(int i=0;i<bestn;i++){ int p=bestpl[i];
        for(int s=0;s<7;s++){ fprintf(f,"%d %d ",pc[p][s]%N,pc[p][s]/N); } fprintf(f,"\n"); }
      fclose(f);
      fflush(stderr);
    }
  }
  fprintf(stderr,"done iters %ld best %d\n",iters,bestn);
  return 0;
}
