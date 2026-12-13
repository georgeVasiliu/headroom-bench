#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504
#define MASK 1023

static int adj[N][6];
static int inS[N], cnt[N];
static int PB[1024];
static int head, m;
static int bestPath[N], bestLen = 0;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int k){ return (int)(rnd()%(unsigned long long)k); }
static inline int P(int i){ return PB[(head+i)&MASK]; }

static void addv(int v,int front){
  if(front){ head=(head-1)&MASK; PB[head]=v; }
  else { PB[(head+m)&MASK]=v; }
  m++; inS[v]=1;
  for(int k=0;k<6;k++) cnt[adj[v][k]]++;
}
static void remfront(void){
  int v=P(0); head=(head+1)&MASK; m--; inS[v]=0;
  for(int k=0;k<6;k++) cnt[adj[v][k]]--;
}
static void remback(void){
  int v=P(m-1); m--; inS[v]=0;
  for(int k=0;k<6;k++) cnt[adj[v][k]]--;
}
static void clearS(void){ head=0; m=0; memset(inS,0,sizeof(inS)); memset(cnt,0,sizeof(cnt)); }

static int getCands(int e,int *out){
  int n=0;
  for(int k=0;k<6;k++){ int w=adj[e][k]; if(!inS[w] && cnt[w]==1) out[n++]=w; }
  return n;
}
/* heuristic score: number of extension options after adding w */
static int onward(int w){
  int n=0;
  for(int k=0;k<6;k++){ int u=adj[w][k]; if(!inS[u] && cnt[u]==1) n++; }
  return n;
}

static void saveBest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestLen;i++){
    int v=bestPath[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}
static void setBest(void){
  if(m>bestLen){ bestLen=m; for(int i=0;i<m;i++) bestPath[i]=P(i); }
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  int mode = argc>2? atoi(argv[2]) : 0;
  unsigned long long seed = argc>3? strtoull(argv[3],0,10) : 12345;
  rs = seed*2654435761ULL + 88172645463325252ULL;
  if(!rs) rs=1;
  /* build adjacency */
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int c=0;
    adj[v][c++]=((x+1)%NX*NY+y)*NZ+z;
    adj[v][c++]=((x+NX-1)%NX*NY+y)*NZ+z;
    adj[v][c++]=(x*NY+(y+1)%NY)*NZ+z;
    adj[v][c++]=(x*NY+(y+NY-1)%NY)*NZ+z;
    adj[v][c++]=(x*NY+y)*NZ+(z+1)%NZ;
    adj[v][c++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
  }
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  double t0=ts.tv_sec+1e-9*ts.tv_nsec;
  double last=t0;
  long long iters=0,restarts=0;
  while(1){
    clock_gettime(CLOCK_MONOTONIC,&ts);
    double now=ts.tv_sec+1e-9*ts.tv_nsec;
    if(now-t0>tlimit) break;
    if(now-last>1.0){ last=now;
      fprintf(stderr,"t=%.1f best=%d iters=%lld restarts=%lld\n",now-t0,bestLen,iters,restarts);
      saveBest("/work/best.txt");
    }
    /* restart: either from scratch or from best */
    clearS();
    if(bestLen>0 && ri(4)!=0){
      for(int i=0;i<bestLen;i++) addv(bestPath[i],0);
      /* random perturbation: remove some from an end */
      int r=1+ri(8);
      for(int i=0;i<r && m>0;i++){ if(ri(2)) remfront(); else remback(); }
    } else {
      int v=ri(N); addv(v,0);
    }
    restarts++;
    int stuck=0;
    while(1){
      iters++;
      int c1[6],c2[6];
      int n1=getCands(P(0),c1), n2=getCands(P(m-1),c2);
      if(n1+n2>0){
        int front, nc, *c;
        if(n1&&n2){ front=ri(2); } else front = n1?1:0;
        if(front){ nc=n1; c=c1; } else { nc=n2; c=c2; }
        int pick;
        if(mode==0) pick=ri(nc);
        else if(mode==1){ /* min onward */
          int bs=9999,bj=0;
          for(int i=0;i<nc;i++){ int s=onward(c[i]); if(s<bs){bs=s;bj=i;} }
          pick=bj;
        } else if(mode==2){ /* max onward */
          int bs=-1,bj=0;
          for(int i=0;i<nc;i++){ int s=onward(c[i]); if(s>bs){bs=s;bj=i;} }
          pick=bj;
        } else { /* random among half best */
          int sc[6]; for(int i=0;i<nc;i++) sc[i]=onward(c[i]);
          int bs=9999; for(int i=0;i<nc;i++) if(sc[i]<bs) bs=sc[i];
          int cand[6],nn=0; for(int i=0;i<nc;i++) if(sc[i]<=bs+1) cand[nn++]=c[i];
          pick=-1; int j=ri(nn); int w=cand[j];
          /* find index */
          for(int i=0;i<nc;i++) if(c[i]==w){pick=i;break;}
        }
        addv(c[pick], front?1:0);
      } else {
        setBest();
        stuck++;
        if(stuck>60) break;
        /* kick */
        int r=1+ri(mode==3?5:4);
        for(int i=0;i<r && m>1;i++){ if(ri(2)) remfront(); else remback(); }
      }
    }
    setBest();
  }
  saveBest("/work/best.txt");
  printf("FINAL %d iters=%lld restarts=%lld\n",bestLen,iters,restarts);
  return 0;
}
