#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef NX
#define NX 7
#define NY 8
#define NZ 9
#endif
#define N (NX*NY*NZ)
#define MAXM (2*N+16)
#define OFF (N+8)

static int dim[3]={NX,NY,NZ};
static int adj[N][6];
static int pos[N];
static int path[MAXM];
static int lo,hi;
static int best[N+2], bestm=0;
static long long nodes, node_limit;
static int aborted;
static unsigned long long rngstate=88172645463325252ULL;
static FILE* outfp;

static inline unsigned long long xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }
static double now(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void build(void){
  int x,y,z,i;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int c=0;
    adj[v][c++]=(((x+1)%NX)*NY+y)*NZ+z;
    adj[v][c++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
    adj[v][c++]=(x*NY+(y+1)%NY)*NZ+z;
    adj[v][c++]=(x*NY+(y+NY-1)%NY)*NZ+z;
    adj[v][c++]=(x*NY+y)*NZ+(z+1)%NZ;
    adj[v][c++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
  }
}
static inline int okadd(int w,int e){
  for(int i=0;i<6;i++){int u=adj[w][i]; if(pos[u]>=0 && u!=e) return 0;}
  return 1;
}
static void save(void){
  int m=hi-lo+1;
  if(m>bestm){
    bestm=m; memcpy(best,path+lo,m*sizeof(int));
    fprintf(outfp,"%d\n",bestm); fflush(outfp);
    FILE* f=fopen("/work/dev/best.txt","w");
    for(int i=0;i<bestm;i++){int v=best[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY; fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
  }
}
static void rec(void){
  if(++nodes>node_limit){ aborted=1; return; }
  int fe=path[lo], be=path[hi];
  int cw[12], sd[12], nc=0;
  for(int i=0;i<6;i++){ int w=adj[fe][i]; if(pos[w]<0 && okadd(w,fe)){cw[nc]=w;sd[nc]=0;nc++;} }
  for(int i=0;i<6;i++){ int w=adj[be][i]; if(pos[w]<0 && okadd(w,be)){cw[nc]=w;sd[nc]=1;nc++;} }
  if(nc==0){ save(); return; }
  int key[12], ord[12];
  for(int i=0;i<nc;i++){
    int w=cw[i], e = sd[i]?be:fe;
    pos[w]=OFF;
    int c=0;
    for(int j=0;j<6;j++){ int u=adj[w][j]; if(pos[u]<0 && okadd(u,w)) c++; }
    for(int j=0;j<6;j++){ int u=adj[e][j]; if(pos[u]<0 && okadd(u,e)) c++; }
    pos[w]=-1;
    key[i]=c; ord[i]=i;
  }
  // shuffle then stable insertion sort by key
  for(int i=nc-1;i>0;i--){int j=rnd(i+1); int t=ord[i];ord[i]=ord[j];ord[j]=t;}
  for(int i=1;i<nc;i++){int v=ord[i],k=key[v],j=i-1; while(j>=0&&key[ord[j]]>k){ord[j+1]=ord[j];j--;} ord[j+1]=v;}
  for(int t=0;t<nc;t++){
    int i=ord[t], w=cw[i];
    if(sd[i]==0){ path[--lo]=w; pos[w]=lo; } else { path[++hi]=w; pos[w]=hi; }
    rec();
    if(sd[i]==0){ pos[w]=-1; lo++; } else { pos[w]=-1; hi--; }
    if(aborted) return;
  }
}
int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):10.0;
  if(argc>2) rngstate = strtoull(argv[2],0,10)*2654435761ULL+12345;
  node_limit = argc>3?atoll(argv[3]):200000;
  outfp = fopen("/work/dev/hist.txt","a");
  build();
  for(int i=0;i<N;i++) pos[i]=-1;
  lo=hi=OFF;
  double t0=now();
  long long restarts=0;
  while(now()-t0 < tl){
    restarts++;
    for(int i=0;i<N;i++) pos[i]=-1;
    if(bestm>0 && rnd(100)<70){
      int keep = bestm - 1 - rnd(bestm/2+1);
      if(keep<1) keep=1;
      lo=OFF; hi=OFF+keep-1;
      for(int i=0;i<keep;i++){ path[OFF+i]=best[i]; pos[best[i]]=OFF+i; }
    } else {
      lo=hi=OFF;
      int v=rnd(N); path[OFF]=v; pos[v]=OFF;
    }
    nodes=0; aborted=0;
    rec();
  }
  fprintf(stderr,"done best=%d restarts=%lld time=%.1f\n",bestm,restarts,now()-t0);
  fprintf(outfp,"final %d\n",bestm);
  return 0;
}
