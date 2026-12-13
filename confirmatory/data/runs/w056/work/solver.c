#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define MAXBUF (2*N+10)

static int adj[N][6];
static int buf[MAXBUF];
static int lo, hi;
static int inpath[N];
static int cnt[N];
static int posb[N];

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xrand(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xrand()%(unsigned long long)n); }

static int best[N]; static int bestlen=0;
static const char* outfile="best.txt";

static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int i=((x*NY+y)*NZ+z), k=0;
    adj[i][k++]=(((x+1)%NX*NY+y))*NZ+z;
    adj[i][k++]=((((x+NX-1)%NX)*NY+y))*NZ+z;
    adj[i][k++]=(x*NY+(y+1)%NY)*NZ+z;
    adj[i][k++]=(x*NY+((y+NY-1)%NY))*NZ+z;
    adj[i][k++]=(x*NY+y)*NZ+(z+1)%NZ;
    adj[i][k++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
  }
}

static inline void add_back(int v){
  buf[hi]=v; posb[v]=hi; hi++; inpath[v]=1;
  for(int k=0;k<6;k++) cnt[adj[v][k]]++;
}
static inline void pop_back(void){
  hi--; int v=buf[hi]; inpath[v]=0;
  for(int k=0;k<6;k++) cnt[adj[v][k]]--;
}
static inline void add_front(int v){
  lo--; buf[lo]=v; posb[v]=lo; inpath[v]=1;
  for(int k=0;k<6;k++) cnt[adj[v][k]]++;
}
static inline void pop_front(void){
  int v=buf[lo]; inpath[v]=0; lo++;
  for(int k=0;k<6;k++) cnt[adj[v][k]]--;
}
static void reset(void){
  while(hi>lo) pop_back();
  lo=hi=N;
}
static void load_best(void){
  reset();
  for(int i=0;i<bestlen;i++) add_back(best[i]);
}
static void save_best(void){
  FILE*f=fopen(outfile,"w");
  if(!f) return;
  for(int i=0;i<bestlen;i++){
    int v=best[i], z=v%NZ, y=(v/NZ)%NY, x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static int cands[8];
static int extend_back(int epspct){
  int e=buf[hi-1];
  int nc=0;
  for(int k=0;k<6;k++){
    int v=adj[e][k];
    if(!inpath[v] && cnt[v]==1) cands[nc++]=v;
  }
  if(!nc) return 0;
  int v;
  if(rnd(100)<epspct) v=cands[rnd(nc)];
  else{
    int bs=1000, nb=0, bestc[8];
    for(int i=0;i<nc;i++){
      int w=cands[i], sc=0;
      for(int k=0;k<6;k++){ int u=adj[w][k]; if(u!=e && cnt[u]>0) sc++; }
      if(sc<bs){bs=sc;nb=0;bestc[nb++]=w;}
      else if(sc==bs) bestc[nb++]=w;
    }
    v=bestc[rnd(nb)];
  }
  add_back(v);
  return 1;
}
static int extend_front(int epspct){
  int e=buf[lo];
  int nc=0;
  for(int k=0;k<6;k++){
    int v=adj[e][k];
    if(!inpath[v] && cnt[v]==1) cands[nc++]=v;
  }
  if(!nc) return 0;
  int v;
  if(rnd(100)<epspct) v=cands[rnd(nc)];
  else{
    int bs=1000, nb=0, bestc[8];
    for(int i=0;i<nc;i++){
      int w=cands[i], sc=0;
      for(int k=0;k<6;k++){ int u=adj[w][k]; if(u!=e && cnt[u]>0) sc++; }
      if(sc<bs){bs=sc;nb=0;bestc[nb++]=w;}
      else if(sc==bs) bestc[nb++]=w;
    }
    v=bestc[rnd(nb)];
  }
  add_front(v);
  return 1;
}
static void regrow(int epspct){
  for(;;){
    int side=rnd(2);
    if(side==0){ if(extend_back(epspct)) continue; if(extend_front(epspct)) continue; }
    else { if(extend_front(epspct)) continue; if(extend_back(epspct)) continue; }
    break;
  }
}

int main(int argc,char**argv){
  double tlim = (argc>1)? atof(argv[1]) : 10.0;
  if(argc>2) rs = strtoull(argv[2],0,10)*2654435761ULL + 12345;
  build();
  reset();
  clock_t t0=clock();
  long iters=0;
  while(1){
    if(((iters&255)==0) && ((double)(clock()-t0)/CLOCKS_PER_SEC > tlim)) break;
    iters++;
    int len=hi-lo;
    if(len<3 || rnd(1000)<3){ reset(); add_back(rnd(N)); }
    else{
      int cut=1+rnd(len/3+1);
      if(cut>=len) cut=len-1;
      int tgt=len-cut;
      int mode=rnd(10);
      if(mode<4){ while(hi-lo>tgt) pop_back(); }
      else if(mode<8){ while(hi-lo>tgt) pop_front(); }
      else { int a=(tgt)/2; while(hi-lo>tgt-a) pop_back(); while(hi-lo>a) pop_front(); }
    }
    regrow(rnd(100)<25?60:0);
    len=hi-lo;
    if(len>bestlen){
      bestlen=len;
      for(int i=0;i<len;i++) best[i]=buf[lo+i];
      save_best();
      printf("iter %ld best %d\n",iters,bestlen); fflush(stdout);
    } else if(len<bestlen-3 && rnd(100)<40){ load_best(); }
  }
  printf("done iters=%ld best=%d\n",iters,bestlen);
  return 0;
}
