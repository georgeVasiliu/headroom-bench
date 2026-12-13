#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define MAXP 30000
typedef unsigned long long u64;
static inline int ctz(u64 x){return __builtin_ctzll(x);}
static u64 rowmask; // bits 0..46
static unsigned int rs=2463534242u;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs;}
static inline int rndi(int n){ return (int)(rnd()% (unsigned)n); }

typedef struct { signed char cx[7], cy[7]; u64 rm[4]; int y0; } Place;
static Place pl[MAXP]; static int npl=0;
// CSR per cell
static int cstart[N*N+1]; static int *clist=NULL; static int nclist=0;

static u64 occ[N];
static int placedAt[N*N]; // placement id or -1

static int baseP[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int ori[8][7][2]; static int nori=0;

static void norm7(int c[7][2], int out[7][2]){
  int mx=999,my=999;
  for(int i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
  for(int i=0;i<7;i++){ out[i][0]=c[i][0]-mx; out[i][1]=c[i][1]-my; }
  // sort
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
    if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int t=out[i][0];out[i][0]=out[j][0];out[j][0]=t;t=out[i][1];out[i][1]=out[j][1];out[j][1]=t;}
  }
}
static void genOrients(){
  int cur[7][2], tmp[7][2], n[7][2], m[7][2];
  memcpy(cur,baseP,sizeof(cur));
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    memcpy(cur,tmp,sizeof(cur));
    norm7(cur,n); int dup=0;
    for(int k=0;k<nori;k++){ int same=1; for(int i=0;i<7;i++) if(ori[k][i][0]!=n[i][0]||ori[k][i][1]!=n[i][1]){same=0;break;} if(same){dup=1;break;} }
    if(!dup){ memcpy(ori[nori],n,sizeof(n)); nori++; }
    for(int i=0;i<7;i++){ m[i][0]=-cur[i][0]; m[i][1]=cur[i][1]; }
    norm7(m,n); dup=0;
    for(int k=0;k<nori;k++){ int same=1; for(int i=0;i<7;i++) if(ori[k][i][0]!=n[i][0]||ori[k][i][1]!=n[i][1]){same=0;break;} if(same){dup=1;break;} }
    if(!dup){ memcpy(ori[nori],n,sizeof(n)); nori++; }
  }
}
static void genPlacements(){
  npl=0;
  for(int o=0;o<nori;o++){
    int w=0,h=0;
    for(int i=0;i<7;i++){ if(ori[o][i][0]+1>w)w=ori[o][i][0]+1; if(ori[o][i][1]+1>h)h=ori[o][i][1]+1; }
    for(int dx=0;dx+w<=N;dx++)for(int dy=0;dy+h<=N;dy++){
      Place *p=&pl[npl]; p->y0=dy; memset(p->rm,0,sizeof(p->rm));
      for(int i=0;i<7;i++){ int x=dx+ori[o][i][0], y=dy+ori[o][i][1]; p->cx[i]=x; p->cy[i]=y; p->rm[y-dy]|=1ULL<<x; }
      npl++;
    }
  }
  // CSR
  int *cnt=calloc(N*N+1,sizeof(int));
  for(int i=0;i<npl;i++) for(int k=0;k<7;k++) cnt[pl[i].cy[k]*N+pl[i].cx[k]]++;
  cstart[0]=0; for(int i=0;i<N*N;i++) cstart[i+1]=cstart[i]+cnt[i];
  nclist=cstart[N*N];
  clist=malloc(sizeof(int)*nclist);
  int *pos=malloc(sizeof(int)*(N*N));
  memcpy(pos,cstart,sizeof(int)*N*N);
  for(int i=0;i<npl;i++) for(int k=0;k<7;k++){ int c=pl[i].cy[k]*N+pl[i].cx[k]; clist[pos[c]++]=i; }
  free(cnt); free(pos);
}
static inline int fits(int id){
  Place *p=&pl[id];
  for(int k=0;k<4;k++) if(p->rm[k] & occ[p->y0+k]) return 0;
  return 1;
}
static inline void putP(int id, int val){
  Place *p=&pl[id];
  for(int k=0;k<4;k++) occ[p->y0+k]^=p->rm[k];
  for(int k=0;k<7;k++) placedAt[p->cy[k]*N+p->cx[k]] = val? id : -1;
}
// solution
static int curIds[512]; static int curN=0;
static int bestIds[512]; static int bestN=0;

static void saveBest(const char* path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<bestN;i++){
    Place*p=&pl[bestIds[i]];
    for(int k=0;k<7;k++) fprintf(f,"%d %d%c",p->cx[k],p->cy[k], k==6?'\n':' ');
  }
  fclose(f);
}

// greedy from scratch
static int greedy(){
  memset(occ,0,sizeof(occ));
  for(int i=0;i<N*N;i++) placedAt[i]=-1;
  curN=0;
  for(int y=0;y<N;y++)for(int x=0;x<N;x++){
    int c=y*N+x;
    if(occ[y]>>x &1ULL) continue;
    int s=cstart[c], e=cstart[c+1];
    int cnt=0; static int buf[128];
    for(int i=s;i<e;i++){ int id=clist[i]; if(fits(id)){ if(cnt<128) buf[cnt++]=id; } }
    if(cnt==0) continue;
    int id=buf[rndi(cnt)];
    putP(id,1); curIds[curN++]=id;
  }
  return curN;
}

// LNS repair
static int box_x0,box_x1,box_y0,box_y1;
static int reg_x0,reg_x1,reg_y0,reg_y1;
static u64 dead[N];
static u64 boxmaskRow;
static int stackIds[512]; static int stackN=0;
static int bestAdd; static int bestIdsLoc[512]; static int bestNLoc;
static long nodes,nodeLimit;

static void dfs(){
  if(++nodes>nodeLimit) return;
  int found=-1;
  for(int y=box_y0;y<=box_y1;y++){
    u64 fr = (~occ[y]) & (~dead[y]) & boxmaskRow;
    if(fr){ found=y*N+ctz(fr); break; }
  }
  if(found<0){ if(stackN>bestAdd){ bestAdd=stackN; bestNLoc=stackN; memcpy(bestIdsLoc,stackIds,sizeof(int)*stackN);} return; }
  int s=cstart[found], e=cstart[found+1];
  static int buf[128]; int cnt=0;
  for(int i=s;i<e;i++){ int id=clist[i]; if(fits(id)){ if(cnt<128) buf[cnt++]=id; } }
  // shuffle
  for(int i=cnt-1;i>0;i--){ int j=rndi(i+1); int t=buf[i];buf[i]=buf[j];buf[j]=t; }
  for(int i=0;i<cnt;i++){
    int id=buf[i]; putP(id,1); stackIds[stackN++]=id;
    dfs();
    stackN--; putP(id,0);
    if(nodes>nodeLimit) return;
  }
  // skip this cell
  int cy=found/N, cx=found%N;
  dead[cy]|=1ULL<<cx;
  dfs();
  dead[cy]&=~(1ULL<<cx);
}

int main(int argc,char**argv){
  rowmask=(1ULL<<N)-1;
  double tlimit = argc>1? atof(argv[1]) : 30.0;
  unsigned int seed = argc>2? (unsigned)atoi(argv[2]) : 1;
  rs = seed*2654435761u+1;
  genOrients(); genPlacements();
  fprintf(stderr,"orientations=%d placements=%d clist=%d\n",nori,npl,nclist);
  clock_t t0=clock();
  // initial greedy
  int b=greedy(); bestN=b; memcpy(bestIds,curIds,sizeof(int)*curN);
  for(int it=0; it<2000; it++){ int c=greedy(); if(c>b){b=c;bestN=c;memcpy(bestIds,curIds,sizeof(int)*curN);} }
  fprintf(stderr,"greedy best=%d (%.2fs)\n",bestN,(double)(clock()-t0)/CLOCKS_PER_SEC);
  saveBest("/work/solution.txt");
  // LNS
  long iters=0, acc=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    iters++;
    // choose region
    int mode = rndi(10);
    int w,h;
    if(mode<6){ w=4+rndi(9); h=4+rndi(9); }
    else if(mode<9){ w=2+rndi(4); h=2+rndi(4); }
    else { w=8+rndi(13); h=8+rndi(13); }
    reg_x0=rndi(N-w+1); reg_y0=rndi(N-h+1); reg_x1=reg_x0+w-1; reg_y1=reg_y0+h-1;
    // remove pieces intersecting region
    static int removed[512]; int nrem=0; static int mark[MAXP];
    for(int y=reg_y0;y<=reg_y1;y++)for(int x=reg_x0;x<=reg_x1;x++){
      int id=placedAt[y*N+x];
      if(id>=0){
        // check not already removed: use a flag array
        if(!mark[id]){ mark[id]=1; removed[nrem++]=id; }
      }
    }
    int oldCount=curN;
    // remove them from curIds
    for(int i=0;i<nrem;i++){ putP(removed[i],0); mark[removed[i]]=0; }
    int newCurN=0;
    for(int i=0;i<curN;i++){ int id=curIds[i]; int isrem=0; for(int j=0;j<nrem;j++) if(removed[j]==id){isrem=1;break;} if(!isrem) curIds[newCurN++]=id; }
    curN=newCurN;
    // dfs repair
    box_x0=reg_x0-3; if(box_x0<0)box_x0=0;
    box_y0=reg_y0-3; if(box_y0<0)box_y0=0;
    box_x1=reg_x1+3; if(box_x1>N-1)box_x1=N-1;
    box_y1=reg_y1+3; if(box_y1>N-1)box_y1=N-1;
    boxmaskRow = ((box_x1-box_x0+1)>=64? ~0ULL : ((1ULL<<(box_x1-box_x0+1))-1))<<box_x0;
    memset(dead,0,sizeof(dead));
    stackN=0; bestAdd=-1; bestNLoc=0; nodes=0;
    nodeLimit = 300 + 4*nrem* (long)(1+rndi(200));
    if(nodeLimit>200000) nodeLimit=200000;
    dfs();
    // apply best
    for(int i=0;i<bestNLoc;i++){ putP(bestIdsLoc[i],1); curIds[curN++]=bestIdsLoc[i]; }
    int newCount=curN;
    if(newCount>bestN){ bestN=newCount; memcpy(bestIds,curIds,sizeof(int)*curN); saveBest("/work/solution.txt"); }
    if(newCount>=oldCount){ acc++; }
    else {
      // revert: remove added, re-add removed
      for(int i=0;i<bestNLoc;i++){ putP(bestIdsLoc[i],0); }
      curN-=bestNLoc;
      for(int i=0;i<nrem;i++){ putP(removed[i],1); curIds[curN++]=removed[i]; }
    }
  }
  fprintf(stderr,"iters=%ld acc=%ld best=%d time=%.1f\n",iters,acc,bestN,(double)(clock()-t0)/CLOCKS_PER_SEC);
  saveBest("/work/solution.txt");
  return 0;
}
