#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504

static int nb[N][6];
static int pos_[N], path_[N], cnt[N], m, nz;
static int bestpath[N], bestm;
static unsigned long long rs;
static long long nodes, nodelimit;

static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build(void){
  int x,y,z,k;
  for(x=0;x<NX;x++) for(y=0;y<NY;y++) for(z=0;z<NZ;z++){
    int v=idx(x,y,z); k=0;
    nb[v][k++]=idx((x+1)%NX,y,z);
    nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z);
    nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ);
    nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}
static void reset(void){ int i; for(i=0;i<N;i++){pos_[i]=-1;cnt[i]=0;} m=0; nz=N; }
static inline void add(int v){
  int i;
  pos_[v]=m; path_[m++]=v;
  if(cnt[v]==0) nz--;
  for(i=0;i<6;i++){ int w=nb[v][i]; cnt[w]++; if(pos_[w]<0 && cnt[w]==1) nz--; }
}
static inline void rem(void){
  int i, v=path_[--m];
  pos_[v]=-1;
  for(i=0;i<6;i++){ int w=nb[v][i]; if(pos_[w]<0 && cnt[w]==1) nz++; cnt[w]--; }
  if(cnt[v]==0) nz++;
}

static void savebest(void){ if(m>bestm){ bestm=m; memcpy(bestpath,path_,sizeof(int)*m); } }

static int cand_buf[8], cand_sc[8];

static void dfs(void){
  if(m>bestm){ bestm=m; memcpy(bestpath,path_,sizeof(int)*m); }
  if(++nodes>nodelimit) return;
  if(m+nz+1<=bestm) return;
  int e=path_[m-1], nc=0, i, j;
  for(i=0;i<6;i++){ int u=nb[e][i]; if(pos_[u]<0 && cnt[u]==1){
      int f=0; for(j=0;j<6;j++) if(pos_[nb[u][j]]<0) f++;
      cand_buf[nc]=u; cand_sc[nc]=f; nc++; } }
  if(!nc) return;
  for(i=1;i<nc;i++){int u=cand_buf[i],s=cand_sc[i]; j=i-1;
    while(j>=0&&cand_sc[j]>s){cand_buf[j+1]=cand_buf[j];cand_sc[j+1]=cand_sc[j];j--;}
    cand_buf[j+1]=u;cand_sc[j+1]=s;}
  for(i=0;i<nc;i++){ add(cand_buf[i]); dfs(); rem(); if(nodes>nodelimit) return; }
}

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }

static int loadpath(const char *fn){
  FILE *f=fopen(fn,"r"); if(!f) return 0; int n=0,x,y,z;
  reset();
  while(fscanf(f,"%d %d %d",&x,&y,&z)==3){ add(idx(x,y,z)); n++; }
  fclose(f); return n;
}
static void savepath(const char *fn){
  FILE *f=fopen(fn,"w"); int i;
  for(i=0;i<bestm;i++){ int v=bestpath[i]; int x=v/(NY*NZ); int r=v%(NY*NZ); int y=r/NZ; int z=r%NZ; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  rs = argc>2?strtoull(argv[2],0,10):12345;
  if(!rs) rs=1;
  nodelimit = argc>3?atoll(argv[3]):200000;
  const char *outf = argc>4?argv[4]:"best.txt";
  const char *inf = argc>5?argv[5]:NULL;
  build();
  bestm=0;
  double t0=now();
  long long restarts=0;
  while(now()-t0 < tlimit){
    reset();
    if(inf && bestm==0){
      int n=loadpath(inf);
      if(n>0){ savebest(); }
      else reset();
    }
    if(m==0){
      int s=(int)(rnd()%N);
      add(s);
      /* greedy fill with Warnsdorff */
      while(m<N){
        int e=path_[m-1], nc=0,i,j;
        for(i=0;i<6;i++){ int u=nb[e][i]; if(pos_[u]<0&&cnt[u]==1){
            int f=0; for(j=0;j<6;j++) if(pos_[nb[u][j]]<0) f++;
            cand_buf[nc]=u; cand_sc[nc]=f; nc++; } }
        if(!nc) break;
        int bi=0; for(i=1;i<nc;i++) if(cand_sc[i]<cand_sc[bi]) bi=i;
        add(cand_buf[bi]);
      }
      savebest();
    }
    nodes=0;
    dfs();
    restarts++;
    if((restarts&1023)==0){ fprintf(stderr,"t=%.1f restarts=%lld best=%d\n", now()-t0, restarts, bestm); }
  }
  savepath(outf);
  printf("best=%d\n",bestm);
  return 0;
}
