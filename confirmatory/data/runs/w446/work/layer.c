#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define NX 7
#define NY 8
#define N 56
static int adj[N][4];
static int blocked[N];
static int inS[N], cnt[N];
static int PB[256]; static long long f,b,pos[N]; static int m;
static int bestP[N], bestLen;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int k){ return (int)(rnd()%(unsigned long long)k); }
static inline int P(long long i){ return PB[(size_t)(i)&255]; }
static void addv(int v,int front){
  if(front){ f--; PB[(size_t)f&255]=v; pos[v]=f; } else { b++; PB[(size_t)b&255]=v; pos[v]=b; }
  inS[v]=1;m++; for(int k=0;k<4;k++) cnt[adj[v][k]]++;
}
static void remback(void){
  int v=P(b); inS[v]=0;pos[v]=-1; for(int k=0;k<4;k++) cnt[adj[v][k]]--; b--; m--;
}
static void clearS(void){ f=128;b=127;m=0; memset(inS,0,sizeof(inS)); memset(cnt,0,sizeof(cnt)); }
static void setBest(void){ if(m>bestLen){ bestLen=m; for(int i=0;i<m;i++) bestP[i]=P(f+i);} }
static int getCands(int e,int*out){ int n=0; for(int k=0;k<4;k++){int w=adj[e][k]; if(!inS[w]&&!blocked[w]&&cnt[w]==1) out[n++]=w;} return n; }
static int detour(int w){
  int u1=-1,u2=-1;
  for(int k=0;k<4;k++){int u=adj[w][k]; if(inS[u]){ if(u1<0)u1=u; else u2=u; }}
  if(u2<0) return 0;
  long long q1=pos[u1],q2=pos[u2]; if(q1>q2){long long t=q1;q1=q2;q2=t;}
  long long d=q2-q1; if(d<2||d>4) return 0;
  if(q1<f) return 0;
  for(long long i=q1+1;i<q2;i++){ int v=P(i); inS[v]=0;pos[v]=-1; for(int k=0;k<4;k++) cnt[adj[v][k]]--; m--; }
  long long sh=d-2;
  if(sh>0){ for(long long i=q2;i<=b;i++){int v=P(i); PB[(size_t)(i-sh)&255]=v; pos[v]=i-sh;} b-=sh; }
  PB[(size_t)(q1+1)&255]=w; pos[w]=q1+1; inS[w]=1; m++;
  for(int k=0;k<4;k++) cnt[adj[w][k]]++;
  return 1;
}
static int try_insert1(void){
  long long len=b-f+1; if(len<3) return 0;
  for(long long t=0;t<len-2;t++){
    long long p1=f+t; int u1=P(p1),u2=P(p1+2);
    for(int i=0;i<4;i++){ int w1=adj[u1][i]; if(inS[w1]||blocked[w1]||cnt[w1]!=1) continue;
      for(int j=0;j<4;j++){ int w2=adj[u2][j]; if(w2==w1||inS[w2]||blocked[w2]||cnt[w2]!=1) continue;
        int ok=0; for(int k=0;k<4;k++) if(adj[w1][k]==w2) ok=1; if(!ok) continue;
        int x=P(p1+1); inS[x]=0;pos[x]=-1; for(int k=0;k<4;k++) cnt[adj[x][k]]--;
        for(long long q=b;q>=p1+2;q--){int v=P(q); PB[(size_t)(q+1)&255]=v; pos[v]=q+1;} b++; m++;
        PB[(size_t)(p1+1)&255]=w1;pos[w1]=p1+1; PB[(size_t)(p1+2)&255]=w2;pos[w2]=p1+2;
        inS[w1]=1;inS[w2]=1; for(int k=0;k<4;k++) cnt[adj[w1][k]]++; for(int k=0;k<4;k++) cnt[adj[w2][k]]++;
        return 1;
      }}
  }
  return 0;
}
/* build long induced path in masked 2D graph; if startcol>=0 that vertex must be an endpoint(front).
   returns length, fills out[] (columns) */
static double now(void);
static int buildLayer(int startcol,int *out,double deadline){
  bestLen=0;
  while(now()<deadline){
    clearS();
    int st = startcol>=0? startcol : ri(N);
    if(blocked[st]) return bestLen;
    addv(st,0);
    int stuck=0;
    while(1){
      int c[4]; int n=getCands(P(b),c);
      if(n>0){ addv(c[ri(n)],0); stuck=0; continue; }
      setBest();
      if(++stuck>2000) break;
      if(ri(2)&&try_insert1()) continue;
      { int w=ri(N); if(!inS[w]&&!blocked[w]&&cnt[w]==2){ if(detour(w)) continue; } }
      if(stuck>200 && ri(4)==0) break;
      { int r=1+ri(5); for(int i=0;i<r&&m>1;i++) remback(); }
    }
    setBest();
  }
  for(int i=0;i<bestLen;i++) out[i]=bestP[i];
  return bestLen;
}
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
int main(int argc,char**argv){
  double tot=argc>1?atof(argv[1]):10.0;
  double perlayer=argc>2?atof(argv[2]):0.12;
  int seed=argc>3?atoi(argv[3]):1;
  rs=(unsigned long long)seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++){ int v=x*NY+y;
    adj[v][0]=((x+1)%NX)*NY+y; adj[v][1]=((x+NX-1)%NX)*NY+y;
    adj[v][2]=x*NY+(y+1)%NY; adj[v][3]=x*NY+(y+NY-1)%NY; }
  double t0=now(); double bestTot=0; int bestLay[9][N]; int bestSz[9]; int bestStart[9];
  int iters=0;
  while(now()-t0<tot){
    iters++;
    int lay[9][N], sz[9], prevUsed[56];
    memset(prevUsed,0,sizeof(prevUsed));
    int entry=-1; int total=0; int ok=1;
    for(int z=0;z<9;z++){
      for(int v=0;v<N;v++) blocked[v]= (z==0)?0: (prevUsed[v] && v!=entry);
      int len=buildLayer(z==0?-1:entry,lay[z],now()+perlayer);
      if(len<2){ ok=0; break; }
      sz[z]=len; total+=len;
      memset(prevUsed,0,sizeof(prevUsed));
      for(int i=0;i<len;i++) prevUsed[lay[z][i]]=1;
      entry=lay[z][len-1];
    }
    if(ok && total>bestTot){ bestTot=total;
      fprintf(stderr,"total=%d iters=%d\n",total,iters);
      FILE*fp=fopen("/work/layer.txt","w");
      for(int z=0;z<9;z++) for(int i=0;i<sz[z];i++){ int c=lay[z][i]; fprintf(fp,"%d %d %d\n",c/NY,c%NY,z); }
      fclose(fp);
    }
  }
  printf("BESTTOT %d iters=%d\n",bestTot,iters);
  return 0;
}
