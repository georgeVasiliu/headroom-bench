#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int nbr[N][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static int used[N];
static int cnt[N];
static int dq[2*N];
static int curbest=0, curbestpath[N];
static int best=0,bestpath[N];
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static long long nodes=0, budget=0;
static int stopped=0;
static int tag=0, randp=8; /* out of 100: probability of random pick */

static void addv(int u){used[u]=1;for(int i=0;i<6;i++)cnt[nbr[u][i]]++;}
static void remv(int u){used[u]=0;for(int i=0;i<6;i++)cnt[nbr[u][i]]--;}

static void savebest(){
  char tmp[80]; sprintf(tmp,"/work/c/b4_%d_%d.txt",tag,best);
  FILE*f=fopen(tmp,"w");
  for(int i=0;i<best;i++){int v=bestpath[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}

static void dfs(int lo,int hi){
  int m=hi-lo;
  if(m>curbest){curbest=m;memcpy(curbestpath,dq+lo,sizeof(int)*m);}
  if(++nodes>budget){stopped=1;return;}
  int e=dq[hi-1];
  int cand[6],f[6],nc=0;
  for(int i=0;i<6;i++){int w=nbr[e][i];if(!used[w]&&cnt[w]==1){cand[nc++]=w;}}
  if(nc==0)return;
  for(int i=0;i<nc;i++){
    int w=cand[i],c=0;
    for(int j=0;j<6;j++){int x=nbr[w][j];if(!used[x]&&cnt[x]==0)c++;}
    f[i]=c;
  }
  for(int i=0;i<nc;i++){
    int bi=i;
    for(int j=i+1;j<nc;j++){
      int better = (f[j]<f[bi]);
      if(f[j]==f[bi]) better = (xr()&1);
      if(better) bi=j;
    }
    int t=cand[i];cand[i]=cand[bi];cand[bi]=t; t=f[i];f[i]=f[bi];f[bi]=t;
  }
  if(nc>1 && rnd(100)<randp){ int k=1+rnd(nc-1); int t=cand[0];cand[0]=cand[k];cand[k]=t; }
  for(int i=0;i<nc;i++){
    int w=cand[i];
    dq[hi]=w;addv(w);
    dfs(lo,hi+1);
    remv(w);
    if(stopped)return;
  }
}

static void loadpath(int*pp,int m){
  memset(used,0,sizeof used);memset(cnt,0,sizeof cnt);
  for(int i=0;i<m;i++){dq[N+i]=pp[i];addv(pp[i]);}
}

int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  double tlimit = argc>1?atof(argv[1]):10.0;
  budget = argc>2?atoll(argv[2]):2000;
  tag = argc>3?atoi(argv[3]):0;
  randp = argc>4?atoi(argv[4]):8;
  if(argc>5) rngstate = (unsigned long long)atoll(argv[5])*2654435761ULL+12345;
  int maxcut = argc>6?atoi(argv[6]):40;
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  int cur[1]; /* placeholder */
  int m=0;
  /* initial: greedy from random start */
  memset(used,0,sizeof used);memset(cnt,0,sizeof cnt);
  int s=rnd(N); dq[N]=s;addv(s);m=1;
  curbest=0;nodes=0;budget=budget;stopped=0;
  dfs(N,N+1);
  m=curbest;memcpy(bestpath,curbestpath,sizeof(int)*m);best=m;savebest();
  loadpath(bestpath,m);
  long long moves=0;
  while(1){
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double el = (t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    if(el>tlimit)break;
    int lo=N,hi=N+m;
    int end = rnd(2); /* 0 = back, 1 = front */
    int mc = maxcut; if(mc>m-2) mc = m-2; if(mc<1)mc=1;
    int L = 1+rnd(mc);
    if(end==0){ for(int i=0;i<L;i++){hi--;remv(dq[hi]);} }
    else { for(int i=0;i<L;i++){remv(dq[lo]);lo++;} }
    curbest=hi-lo; memcpy(curbestpath,dq+lo,sizeof(int)*(hi-lo));
    nodes=0;stopped=0;
    dfs(lo,hi);
    moves++;
    /* rebuild state from curbest */
    int nl=curbest;
    /* accept if not much worse */
    if(nl >= m-2 || nl>best){
      m=nl;memcpy(dq+N,curbestpath,sizeof(int)*nl); /* note: curbestpath is a contiguous copy; reload used/cnt */
      loadpath(curbestpath,nl);
    } else {
      /* revert to previous full path: we saved nothing... so reload best path */
      /* to keep simple: revert to current path by rebuilding from a saved copy */
      m=0;
    }
    if(m==0){
      /* full restart from best */
      m=best; loadpath(bestpath,m);
    }
    if(nl>best){best=nl;memcpy(bestpath,curbestpath,sizeof(int)*nl);savebest();}
  }
  printf("FINAL %d moves %lld\n",best,moves);
  return 0;
}
