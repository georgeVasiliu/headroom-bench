#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nb[NV][6];
static unsigned char cnt[NV], vis[NV];
static int path_[NV]; static int plen;
static int best[NV]; static int blen = 0;

static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}

static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static double tstart, TLIM;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xrand(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xrand()% (unsigned long long)n);}

static void build(void){
  int x,y,z;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=idx(x,y,z),t=0;
    nb[v][t++]=idx((x+1)%NX,y,z);
    nb[v][t++]=idx((x+NX-1)%NX,y,z);
    nb[v][t++]=idx(x,(y+1)%NY,z);
    nb[v][t++]=idx(x,(y+NY-1)%NY,z);
    nb[v][t++]=idx(x,y,(z+1)%NZ);
    nb[v][t++]=idx(x,y,(z+NZ-1)%NZ);
  }
}

static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  if(!f) return;
  for(int i=0;i<blen;i++){
    int v=best[i];
    int z=v%NZ, y=(v/NZ)%NY, x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static inline void addv(int w){ vis[w]=1; path_[plen++]=w; for(int i=0;i<6;i++) cnt[nb[w][i]]++; }
static inline void remv(int w){ plen--; vis[w]=0; for(int i=0;i<6;i++) cnt[nb[w][i]]--; }

static long long nodes, nodebudget;

static void dfs(void){
  if(plen>blen){ memcpy(best,path_,sizeof(int)*plen); blen=plen; savebest(); }
  if(nodes++>nodebudget) return;
  int h=path_[plen-1];
  int cand[6],sc[6],nc=0;
  for(int i=0;i<6;i++){
    int w=nb[h][i];
    if(vis[w]||cnt[w]!=1) continue;
    int s=0;
    for(int j=0;j<6;j++){int u=nb[w][j]; if(!vis[u]&&cnt[u]==0) s++;}
    cand[nc]=w; sc[nc]=s; nc++;
  }
  if(nc==0) return;
  /* insertion sort ascending by score, random tiebreak by shuffling first */
  for(int i=nc-1;i>0;i--){int j=rnd(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;t=sc[i];sc[i]=sc[j];sc[j]=t;}
  for(int i=1;i<nc;i++){
    int c=cand[i],s=sc[i],j=i-1;
    while(j>=0&&sc[j]>s){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;}
    cand[j+1]=c;sc[j+1]=s;
  }
  for(int i=0;i<nc;i++){
    addv(cand[i]);
    dfs();
    remv(cand[i]);
    if(nodes>nodebudget) return;
  }
}

static void reset_state(void){
  memset(cnt,0,sizeof(cnt));
  memset(vis,0,sizeof(vis));
  plen=0;
}

int main(int argc,char**argv){
  build();
  TLIM = (argc>1)? atof(argv[1]) : 20.0;
  rs ^= (unsigned long long)(argc>2? atoi(argv[2]) : 12345)*0x9E3779B97F4A7C15ULL;
  for(int i=0;i<50;i++) xrand();
  tstart=now();
  long long iter=0;
  double lastrep=0;
  while(now()-tstart < TLIM){
    iter++;
    {double tn=now(); if(tn-lastrep>2.0){lastrep=tn; fprintf(stderr,"t=%.1f best=%d iter=%lld\n",tn-tstart,blen,iter);}}
    reset_state();
    int start=rnd(NV);
    addv(start);
    /* budget schedule: alternate small and large */
    nodebudget = (iter%4==0)? 200000 : ((iter%4==1)? 20000 : ((iter%4==2)? 2000 : 200));
    nodes=0;
    dfs();
    if(now()-tstart>=TLIM) break;
    /* LNS phase: take prefix of best, extend */
    if(blen>10){
      for(int rep=0;rep<3;rep++){
        reset_state();
        int cut = blen - rnd(blen/2+1); /* prefix length */
        if(cut<1) cut=1;
        for(int i=0;i<cut;i++) addv(best[i]);
        nodes=0; nodebudget=50000;
        dfs();
        if(now()-tstart>=TLIM) break;
      }
    }
  }
  fprintf(stderr,"best=%d iters=%lld\n",blen,iter);
  savebest();
  return 0;
}
