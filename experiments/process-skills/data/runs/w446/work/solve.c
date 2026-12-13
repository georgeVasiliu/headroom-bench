#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504
#define MASK 1023

static int adj[N][6];
static uint64_t adjb[N][8];
static int inS[N], cnt[N];
static int PB[1024];
static long long f, b;          /* absolute positions of front/back */
static long long pos[N];
static int m;
static int list2[N], p2i[N], n2;   /* vertices outside S with cnt==2 */

static int bestPath[N], bestLen = 0;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int k){ return (int)(rnd()%(unsigned long long)k); }
static inline int P(long long i){ return PB[(size_t)(i)&MASK]; }

static void upd2(int v){
  int should = (!inS[v] && cnt[v]==2);
  int is = (p2i[v]>=0);
  if(should && !is){ p2i[v]=n2; list2[n2++]=v; }
  else if(!should && is){ int i=p2i[v]; int u=list2[--n2]; list2[i]=u; p2i[u]=i; p2i[v]=-1; }
}
static void addv(int v,int front){
  if(front){ f--; PB[(size_t)f&MASK]=v; pos[v]=f; }
  else { b++; PB[(size_t)b&MASK]=v; pos[v]=b; }
  inS[v]=1; m++;
  for(int k=0;k<6;k++){ int u=adj[v][k]; cnt[u]++; upd2(u); }
  upd2(v);
}
static void remv(int front){
  int v = front? P(f) : P(b);
  inS[v]=0; pos[v]=-1;
  for(int k=0;k<6;k++){ int u=adj[v][k]; cnt[u]--; upd2(u); }
  upd2(v);
  if(front) f++; else b--;
  m--;
}
static void clearS(void){
  f=512; b=511; m=0;
  memset(inS,0,sizeof(inS)); memset(cnt,0,sizeof(cnt));
  memset(p2i,-1,sizeof(p2i)); n2=0;
}
static void setBest(void){
  if(m>bestLen){ bestLen=m; for(int i=0;i<m;i++) bestPath[i]=P(f+i); }
}
static void saveBest(const char*fn){
  if(bestLen<=0) return;
  FILE*fp=fopen(fn,"w");
  for(int i=0;i<bestLen;i++){ int v=bestPath[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
    fprintf(fp,"%d %d %d\n",x,y,z); }
  fclose(fp);
}
static int getCands(int e,int *out){
  int n=0;
  for(int k=0;k<6;k++){ int w=adj[e][k]; if(!inS[w] && cnt[w]==1) out[n++]=w; }
  return n;
}
/* detour: w outside S with cnt==2 at positions p1<p2 ; splice out middle.
   returns length change (2-d) or INT_MIN if impossible. */
static int detour(int w){
  int u1=-1,u2=-1;
  for(int k=0;k<6;k++){ int u=adj[w][k]; if(inS[u]){ if(u1<0)u1=u; else u2=u; } }
  if(u2<0) return -1000000;
  long long q1=pos[u1], q2=pos[u2];
  if(q1>q2){ long long t=q1;q1=q2;q2=t; int tt=u1;u1=u2;u2=tt; }
  long long d=q2-q1;
  if(d<2) return -1000000;
  if(d>4) return -1000000;
  /* remove positions q1+1 .. q2-1 */
  for(long long i=q1+1;i<q2;i++){
    int v=P(i);
    inS[v]=0; pos[v]=-1;
    for(int k=0;k<6;k++){ int u=adj[v][k]; cnt[u]--; upd2(u); }
    upd2(v);
  }
  long long shift=d-1;
  /* move suffix q2..b down by shift */
  for(long long i=q2;i<=b;i++){
    int v=P(i); PB[(size_t)(i-shift)&MASK]=v; pos[v]=i-shift;
  }
  b-=shift; m-=shift;
  /* insert w at position q1+1 */
  PB[(size_t)(q1+1)&MASK]=w; pos[w]=q1+1; inS[w]=1; m++;
  for(int k=0;k<6;k++){ int u=adj[w][k]; cnt[u]++; upd2(u); }
  upd2(w);
  return (int)(2-d);
}
static void kick(int mode){
  if(m<=1) return;
  if(mode==0){ int r=1+ri(6); for(int i=0;i<r&&m>1;i++){ if(ri(2)) remv(1); else remv(0);} }
  else if(mode==1){ /* truncate at random middle */
    int cut=ri(m); for(int i=0;i<cut&&m>1;i++) remv(0);
    int r=ri(3); for(int i=0;i<r&&m>1;i++) remv(1);
  } else { /* truncate from a random end to random fraction */
    int r=1+ri(m/2+1); if(ri(2)){ for(int i=0;i<r&&m>1;i++) remv(1);} else { for(int i=0;i<r&&m>1;i++) remv(0);} }
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  int seed = argc>2? atoi(argv[2]) : 1;
  int dp = argc>3? atoi(argv[3]) : 90;   /* detour probability */
  rs = (unsigned long long)seed*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int c=0;
    adj[v][c++]=(((x+1)%NX)*NY+y)*NZ+z;
    adj[v][c++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
    adj[v][c++]=(x*NY+(y+1)%NY)*NZ+z;
    adj[v][c++]=(x*NY+(y+NY-1)%NY)*NZ+z;
    adj[v][c++]=(x*NY+y)*NZ+(z+1)%NZ;
    adj[v][c++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
  }
  memset(adjb,0,sizeof(adjb));
  for(int v=0;v<N;v++) for(int k=0;k<6;k++){ int w=adj[v][k]; adjb[v][w>>6]|=1ULL<<(w&63); }
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  double t0=ts.tv_sec+1e-9*ts.tv_nsec, last=t0;
  long long iters=0,restarts=0,detours=0;
  while(1){
    clock_gettime(CLOCK_MONOTONIC,&ts);
    double now=ts.tv_sec+1e-9*ts.tv_nsec;
    if(now-t0>tlimit) break;
    if(now-last>2.0){ last=now;
      fprintf(stderr,"t=%.1f best=%d it=%lld rs=%lld det=%lld\n",now-t0,bestLen,iters,restarts,detours);
      saveBest("/work/best.txt");
    }
    clearS();
    if(bestLen>0 && ri(3)!=0){
      for(int i=0;i<bestLen;i++) addv(bestPath[i],0);
      kick(ri(2));
    } else {
      addv(ri(N),0);
    }
    restarts++;
    int nostuck=0;
    while(1){
      iters++;
      int c1[6],c2[6];
      int n1=getCands(P(f),c1), n2c=getCands(P(b),c2);
      if(n1+n2c>0){
        int front,nc,*c;
        if(n1&&n2c) front=ri(2); else front=n1?1:0;
        if(front){nc=n1;c=c1;} else {nc=n2c;c=c2;}
        addv(c[ri(nc)], front);
        continue;
      }
      setBest();
      if(++nostuck>4000) break;
      /* try detour */
      if(n2>0 && ri(100)<dp){
        int tries=0, ok=0;
        while(tries<8 && n2>0){
          int w=list2[ri(n2)];
          int r=detour(w);
          if(r>-100000){ ok=1; detours++; break; }
          tries++;
        }
        if(ok) continue;
      }
      if(nostuck>300 && ri(4)==0){ /* occasional hard restart */
        break;
      }
      kick(ri(3));
    }
    setBest();
  }
  saveBest("/work/best.txt");
  printf("FINAL %d it=%lld rs=%lld det=%lld\n",bestLen,iters,restarts,detours);
  return 0;
}
