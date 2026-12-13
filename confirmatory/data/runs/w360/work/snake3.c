#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
#define MAXK 200

int nbr[NV][6];
int cnt[NV], pos[NV];
int path[NV], plen;
int best[NV], blen;
int dfs_snap[NV], dfs_best_len;
long long dfsnodes, dfslimit;
unsigned long long rs;
double TL;
int noise, mode;
double temp;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }
static inline double rndf(void){ return (xr()>>11)*(1.0/9007199254740992.0); }

int IDX(int x,int y,int z){ return (x*NY+y)*NZ+z; }

void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=IDX(x,y,z),k=0;
    nbr[v][k++]=IDX((x+1)%NX,y,z);
    nbr[v][k++]=IDX((x+NX-1)%NX,y,z);
    nbr[v][k++]=IDX(x,(y+1)%NY,z);
    nbr[v][k++]=IDX(x,(y+NY-1)%NY,z);
    nbr[v][k++]=IDX(x,y,(z+1)%NZ);
    nbr[v][k++]=IDX(x,y,(z+NZ-1)%NZ);
  }
}
static inline void addv(int w){ pos[w]=plen; path[plen++]=w; for(int i=0;i<6;i++) cnt[nbr[w][i]]++; }
static inline void popv(void){ int w=path[--plen]; pos[w]=-1; for(int i=0;i<6;i++) cnt[nbr[w][i]]--; }
static inline int ncand(int w){ int c=0; for(int i=0;i<6;i++){int u=nbr[w][i]; if(pos[u]<0&&cnt[u]==1)c++;} return c; }

void grext(void){
  int e=path[plen-1];
  for(;;){
    int cand[6],nc=0;
    for(int i=0;i<6;i++){ int u=nbr[e][i]; if(pos[u]<0&&cnt[u]==1) cand[nc++]=u; }
    if(!nc) return;
    int w;
    if(rnd(1000)<noise) w=cand[rnd(nc)];
    else if(mode==2) w=cand[rnd(nc)];
    else {
      int mv = (mode==0)? 99 : -1, vals[6];
      for(int i=0;i<nc;i++){ int c=ncand(cand[i]); vals[i]=c; if(mode==0? c<mv : c>mv) mv=c; }
      int pick[6],np=0;
      for(int i=0;i<nc;i++) if(vals[i]==mv) pick[np++]=cand[i];
      w=pick[rnd(np)];
    }
    addv(w); e=w;
  }
}

/* insert any vertex that has exactly 2 path-neighbours which are consecutive in the path */
int polish(void){
  int tot=0;
  for(;;){
    int found=-1, at=-1;
    for(int v=0;v<NV;v++){
      if(pos[v]>=0 || cnt[v]!=2) continue;
      int a=-1,b=-1;
      for(int i=0;i<6;i++){ int u=nbr[v][i]; if(pos[u]>=0){ if(a<0)a=u; else b=u; } }
      int pa=pos[a], pb=pos[b];
      if(pa>pb){int t=pa;pa=pb;pb=t;}
      if(pb==pa+1){ found=v; at=pa; break; }
    }
    if(found<0) break;
    /* insert found between path[at] and path[at+1] */
    static int tail[MAXK>NV?MAXK:NV];
    int tl=plen-1-at;
    for(int i=0;i<tl;i++) tail[i]=path[at+1+i];
    for(int i=0;i<tl;i++) popv();
    addv(found);
    for(int i=0;i<tl;i++) addv(tail[i]);
    tot++;
  }
  return tot;
}

void dfs(int e){
  if(plen>dfs_best_len){ dfs_best_len=plen; memcpy(dfs_snap,path,plen*sizeof(int)); }
  if(++dfsnodes>dfslimit) return;
  int cand[6],nc=0, vals[6];
  for(int i=0;i<6;i++){ int u=nbr[e][i]; if(pos[u]<0&&cnt[u]==1){ vals[nc]=ncand(u); cand[nc++]=u; } }
  for(int i=1;i<nc;i++){ int c=cand[i],v=vals[i],j=i-1; while(j>=0&&vals[j]>v){vals[j+1]=vals[j];cand[j+1]=cand[j];j--;} vals[j+1]=v;cand[j+1]=c; }
  for(int i=0;i<nc;i++){ addv(cand[i]); dfs(cand[i]); popv(); if(dfsnodes>dfslimit) return; }
}

void savebest(void){
  FILE*f=fopen("/work/sol_best.txt","w");
  for(int i=0;i<blen;i++){ int z=best[i]%NZ; int t=best[i]/NZ; int y=t%NY; int x=t/NY; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
}

void reverse_path(void){
  for(int i=0;i<plen;i++) pos[path[i]]=-1;
  for(int i=0;i<plen/2;i++){ int t=path[i]; path[i]=path[plen-1-i]; path[plen-1-i]=t; }
  for(int i=0;i<plen;i++) pos[path[i]]=i;
}

int main(int argc,char**argv){
  TL = argc>1? atof(argv[1]) : 30;
  rs = argc>2? strtoull(argv[2],0,10) : 12345;
  noise = argc>3? atoi(argv[3]) : 100;
  mode = argc>4? atoi(argv[4]) : 1;
  int KMAX = argc>5? atoi(argv[5]) : 20;
  double DFSF = argc>6? atof(argv[6]) : 0.01;
  int RESTP = argc>7? atoi(argv[7]) : 300;
  temp = argc>8? atof(argv[8]) : 0.0;
  int POLP = argc>9? atoi(argv[9]) : 64;   /* 1/POLP chance per iteration */
  build();
  memset(pos,-1,sizeof pos); memset(cnt,0,sizeof cnt); plen=0; blen=0;
  clock_t t0=clock();
  long long iters=0;
  static int saved[MAXK];
  while(((double)(clock()-t0))/CLOCKS_PER_SEC < TL){
    iters++;
    if(plen<2 || rnd(100000)<RESTP){
      while(plen) popv();
      addv(rnd(NV));
      grext();
      polish();
    } else {
      int k=1+rnd(KMAX); if(k>=plen) k=plen-1; if(k<1)k=1;
      for(int i=0;i<k;i++){ saved[i]=path[plen-1]; popv(); }
      int base=plen;
      grext();
      int total=base+k;
      int accept = (plen >= total - (int)temp);
      if(!accept){
        while(plen>base) popv();
        for(int i=k-1;i>=0;i--) addv(saved[i]);
      }
      if(rnd(POLP)==0) polish();
      if(rnd(1000)<20) reverse_path();
    }
    if(plen>blen){ blen=plen; memcpy(best,path,plen*sizeof(int)); savebest(); }
  }
  printf("iters=%lld blen=%d\n",iters,blen);
  return 0;
}
