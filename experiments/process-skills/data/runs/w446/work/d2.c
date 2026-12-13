#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define NX 7
#define NY 8
#define N 56
#define D 4
static int adj[N][D];
static int inS[N], cnt[N];
static int PB[256];
static long long f,b,pos[N];
static int m;
static int bestPath[N], bestLen=0;
static int fixA=-1, fixB=-1;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int k){ return (int)(rnd()%(unsigned long long)k); }
static inline int P(long long i){ return PB[(size_t)(i)&255]; }
static void addv(int v,int front){
  if(front){ f--; PB[(size_t)f&255]=v; pos[v]=f; } else { b++; PB[(size_t)b&255]=v; pos[v]=b; }
  inS[v]=1;m++; for(int k=0;k<D;k++) cnt[adj[v][k]]++;
}
static void remv(int front){
  int v=front?P(f):P(b); inS[v]=0;pos[v]=-1;
  for(int k=0;k<D;k++) cnt[adj[v][k]]--;
  if(front)f++; else b--; m--;
}
static void clearS(void){ f=128;b=127;m=0; memset(inS,0,sizeof(inS)); memset(cnt,0,sizeof(cnt)); }
static void setBest(void){ if(m>bestLen){ bestLen=m; for(int i=0;i<m;i++) bestPath[i]=P(f+i);} }
static int getCands(int e,int*out){ int n=0; for(int k=0;k<D;k++){int w=adj[e][k]; if(!inS[w]&&cnt[w]==1) out[n++]=w;} return n; }
static int detour(int w){
  int u1=-1,u2=-1;
  for(int k=0;k<D;k++){int u=adj[w][k]; if(inS[u]){ if(u1<0)u1=u; else u2=u; }}
  if(u2<0) return 0;
  long long q1=pos[u1],q2=pos[u2]; if(q1>q2){long long t=q1;q1=q2;q2=t;}
  long long d=q2-q1; if(d<2||d>4) return 0;
  for(long long i=q1+1;i<q2;i++){ int v=P(i); inS[v]=0;pos[v]=-1; for(int k=0;k<D;k++) cnt[adj[v][k]]--; m--; }
  long long sh=d-2;
  if(sh>0){ for(long long i=q2;i<=b;i++){int v=P(i); PB[(size_t)(i-sh)&255]=v; pos[v]=i-sh;} b-=sh; }
  PB[(size_t)(q1+1)&255]=w; pos[w]=q1+1; inS[w]=1; m++;
  for(int k=0;k<D;k++) cnt[adj[w][k]]++;
  return 1;
}
static int try_insert1(void){
  long long len=b-f+1; if(len<3) return 0;
  for(long long t=0;t<len-2;t++){
    long long p1=f+t; int u1=P(p1),u2=P(p1+2);
    for(int i=0;i<D;i++){ int w1=adj[u1][i]; if(inS[w1]||cnt[w1]!=1) continue;
      for(int j=0;j<D;j++){ int w2=adj[u2][j]; if(w2==w1||inS[w2]||cnt[w2]!=1) continue;
        int ok=0; for(int k=0;k<D;k++) if(adj[w1][k]==w2) ok=1; if(!ok) continue;
        int x=P(p1+1); inS[x]=0;pos[x]=-1; for(int k=0;k<D;k++) cnt[adj[x][k]]--;
        for(long long q=b;q>=p1+2;q--){int v=P(q); PB[(size_t)(q+1)&255]=v; pos[v]=q+1;} b++; m++;
        PB[(size_t)(p1+1)&255]=w1;pos[w1]=p1+1; PB[(size_t)(p1+2)&255]=w2;pos[w2]=p1+2;
        inS[w1]=1;inS[w2]=1; for(int k=0;k<D;k++) cnt[adj[w1][k]]++; for(int k=0;k<D;k++) cnt[adj[w2][k]]++;
        return 1;
      }}
  }
  return 0;
}
static void kick(void){
  if(m<=1) return;
  int r=1+ri(4); for(int i=0;i<r&&m>1;i++){ if(ri(2)) remv(1); else remv(0);} 
}
int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):5.0; int seed=argc>2?atoi(argv[2]):1;
  fixA=argc>3?atoi(argv[3]):-1; fixB=argc>4?atoi(argv[4]):-1;
  rs=(unsigned long long)seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++){ int v=x*NY+y;
    adj[v][0]=((x+1)%NX)*NY+y; adj[v][1]=((x+NX-1)%NX)*NY+y;
    adj[v][2]=x*NY+(y+1)%NY; adj[v][3]=x*NY+(y+NY-1)%NY; }
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  double t0=ts.tv_sec+1e-9*ts.tv_nsec;
  long long it=0;
  while(1){
    clock_gettime(CLOCK_MONOTONIC,&ts); double now=ts.tv_sec+1e-9*ts.tv_nsec;
    if(now-t0>tlimit) break;
    clearS();
    int st,en;
    if(fixA>=0){ st=fixA; en=fixB; } else { st=ri(N); en=-1; }
    addv(st,0);
    if(en>=0 && en!=st){ addv(en,1); if(!((cnt[st]==1)&&(cnt[en]==1))) { /* not adjacent: invalid start */ } }
    int stuck=0;
    while(1){
      it++;
      int c1[D],c2[D];
      int n1=getCands(P(f),c1),n2=getCands(P(b),c2);
      if(n1+n2>0){ int fr,nc,*c; if(n1&&n2) fr=ri(2); else fr=n1?1:0; if(fr){nc=n1;c=c1;}else{nc=n2;c=c2;} addv(c[ri(nc)],fr); continue; }
      setBest();
      if(++stuck>3000) break;
      if(try_insert1()) continue;
      if(m>2 && ri(2)){ int w=ri(N); if(!inS[w]&&cnt[w]==2) { if(detour(w)) continue; } }
      if(stuck>300 && ri(4)==0) break;
      kick();
    }
    setBest();
  }
  printf("2D best=%d :", bestLen);
  for(int i=0;i<bestLen;i++) printf(" %d",bestPath[i]);
  printf("\n");
  return 0;
}
