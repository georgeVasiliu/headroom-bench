#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 504
static int adj[N][6];
static uint64_t occ[8];
static int best[N], bestm;
static int rndstate;
static long nodes, limit;
static int pbuf[2*N];

static inline unsigned rnd(){ rndstate ^= rndstate<<13; rndstate ^= rndstate>>17; rndstate ^= rndstate<<5; return (unsigned)rndstate; }
static inline int inS(int v){return (int)((occ[v>>6]>>(v&63))&1ULL);}
static inline void setS(int v){occ[v>>6]|=1ULL<<(v&63);}
static inline void clrS(int v){occ[v>>6]&=~(1ULL<<(v&63));}
static inline int vid(int x,int y,int z){return x*72+y*9+z;}

static void buildgraph(){
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=vid(x,y,z), k=0;
    adj[v][k++]=vid((x+1)%7,y,z); adj[v][k++]=vid((x+6)%7,y,z);
    adj[v][k++]=vid(x,(y+1)%8,z); adj[v][k++]=vid(x,(y+7)%8,z);
    adj[v][k++]=vid(x,y,(z+1)%9); adj[v][k++]=vid(x,y,(z+8)%9);
  }
}
static inline int cntS(int v){int c=0;for(int i=0;i<6;i++) c+=inS(adj[v][i]); return c;}
static int freeDeg(int u){
  int c=0;
  for(int i=0;i<6;i++){int w=adj[u][i]; if(!inS(w) && cntS(w)==0) c++;}
  return c;
}
typedef struct { int end; int v; int f; } Cand;

static int dfs(int m){
  nodes++;
  if(m>bestm){ bestm=m; memcpy(best,pbuf,m*sizeof(int)); }
  if(nodes>=limit) return 1;
  Cand c[12]; int nc=0;
  int ends[2]={pbuf[m-1],pbuf[0]};
  for(int e=0;e<2;e++){
    int v=ends[e];
    for(int i=0;i<6;i++){
      int u=adj[v][i];
      if(inS(u)) continue;
      if(cntS(u)!=1) continue;
      c[nc].end=e; c[nc].v=u; c[nc].f=freeDeg(u); nc++;
    }
  }
  for(int i=0;i<nc;i++) c[i].f = c[i].f*16 + (int)(rnd()%16);
  for(int i=1;i<nc;i++){ Cand t=c[i]; int j=i-1; while(j>=0&&c[j].f>t.f){c[j+1]=c[j];j--;} c[j+1]=t; }
  for(int i=0;i<nc;i++){
    int u=c[i].v;
    setS(u);
    int nm;
    if(c[i].end==0){ pbuf[m]=u; nm=m+1; }
    else { memmove(pbuf+1,pbuf,m*sizeof(int)); pbuf[0]=u; nm=m+1; }
    int r=dfs(nm);
    if(c[i].end!=0){ memmove(pbuf,pbuf+1,m*sizeof(int)); }
    clrS(u);
    if(r) return 1;
  }
  return 0;
}

static void savecsv(const char*fn,int *p,int m){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<m;i++){int v=p[i]; fprintf(f,"%d %d %d\n",v/72,(v%72)/9,v%9);}
  fclose(f);
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  rndstate = argc>2? (unsigned)atoi(argv[2]) : 12345;
  limit = argc>3? atol(argv[3]) : 2000;
  int K = argc>4? atoi(argv[4]) : 30;
  int pbest = argc>5? atoi(argv[5]) : 70; /* percent chance to seed from best */
  buildgraph();
  clock_t t0=clock();
  long iters=0;
  /* initial random greedy */
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit) break;
    iters++;
    memset(occ,0,sizeof(occ));
    if(bestm>0 && (int)(rnd()%100)<pbest){
      int m=bestm;
      memcpy(pbuf,best,m*sizeof(int));
      int k1=rnd()%(K+1), k2=rnd()%(K+1);
      if(k1+k2>=m) { k1=0;k2=0; }
      int lo=k2, hi=m-k1;
      memmove(pbuf,pbuf+lo,(hi-lo)*sizeof(int));
      m=hi-lo;
      for(int i=0;i<m;i++) setS(pbuf[i]);
      nodes=0; dfs(m);
    } else {
      int s=rnd()%N; pbuf[0]=s; setS(s);
      nodes=0; dfs(1);
    }
  }
  fprintf(stderr,"iters=%ld best=%d\n",iters,bestm);
  savecsv("/work/best.txt",best,bestm);
  printf("SCORE %d\n",bestm);
  return 0;
}
