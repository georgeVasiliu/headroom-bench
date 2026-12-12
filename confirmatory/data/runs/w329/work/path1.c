#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nb[N][6];
static int in[N], deg[N];
static int P[N], m;          /* current path */
static int BP[N], bm;        /* best path */

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return (unsigned)(rngstate>>11); }
static inline double rndd(void){ return (rnd()&0xFFFFFF)/16777216.0; }
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }

void build(void){
  int x,y,z;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=idx(x,y,z), mm=0;
    nb[v][mm++]=idx((x+1)%NX,y,z);
    nb[v][mm++]=idx((x+NX-1)%NX,y,z);
    nb[v][mm++]=idx(x,(y+1)%NY,z);
    nb[v][mm++]=idx(x,(y+NY-1)%NY,z);
    nb[v][mm++]=idx(x,y,(z+1)%NZ);
    nb[v][mm++]=idx(x,y,(z+NZ-1)%NZ);
  }
}
static inline void addV(int v){ int k; in[v]=1; P[m++]=v; for(k=0;k<6;k++) deg[nb[v][k]]++; }
static inline void remV(void){ int v=P[--m],k; in[v]=0; for(k=0;k<6;k++) deg[nb[v][k]]--; }

/* greedy extend from front or back; returns nothing */
static void extendAll(int noisy){
  int changed=1;
  while(changed){
    changed=0;
    /* front = P[0], back = P[m-1] */
    for(int side=0;side<2;side++){
      int u = side? P[m-1] : P[0];
      int cand[6], nc=0, bestsc=-1;
      for(int k=0;k<6;k++){ int v=nb[u][k]; if(deg[v]==1){ 
          int sc=0; for(int j=0;j<6;j++){ int w=nb[v][j]; if(deg[w]==0) sc++; }
          if(noisy) sc = sc*4 + (int)(rnd()%5);
          cand[nc]=v; if(sc>bestsc) bestsc=sc; nc++;
        } }
      if(nc==0) continue;
      /* pick random among those with bestsc */
      int pick=-1, cnt=0;
      for(int i=0;i<nc;i++){ int v=cand[i]; int sc=0; for(int j=0;j<6;j++){ int w=nb[v][j]; if(deg[w]==0) sc++; } if(noisy) sc=sc*4+(int)(rnd()%5);
        (void)sc; }
      /* recompute cleanly: choose among candidates with maximal (freeness) */
      int bs=-1;
      for(int i=0;i<nc;i++){ int v=cand[i]; int sc=0; for(int j=0;j<6;j++){ int w=nb[v][j]; if(deg[w]==0) sc++; } if(sc>bs) bs=sc; }
      int pool[6], np=0;
      for(int i=0;i<nc;i++){ int v=cand[i]; int sc=0; for(int j=0;j<6;j++){ int w=nb[v][j]; if(deg[w]==0) sc++; } if(sc==bs) pool[np++]=v; }
      pick = pool[noisy? (int)(rnd()%np) : 0];
      /* prepend or append */
      if(side==0){ for(int i=m;i>0;i--) P[i]=P[i-1]; m++; P[0]=pick; in[pick]=1; for(int k=0;k<6;k++) deg[nb[pick][k]]++; }
      else addV(pick);
      changed=1;
    }
  }
}

int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 10.0;
  long long seed = argc>2? atoll(argv[2]) : 1;
  rngstate ^= (unsigned long long)(seed*2654435761u+7u);
  build();
  bm=0;
  clock_t t0=clock();
  long long runs=0;
  int K = argc>3? atoi(argv[3]) : 30;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>timelimit) break;
    /* start from scratch at a random vertex, greedy */
    memset(in,0,sizeof(in)); memset(deg,0,sizeof(deg)); m=0;
    addV((int)(rnd()%N));
    extendAll(1);
    runs++;
    if(m>bm){ bm=m; memcpy(BP,P,sizeof(int)*m); }
    /* ILS: truncate and regrow */
    int stall=0;
    while(stall<300){
      double e2=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(e2>timelimit) break;
      int before=m;
      int k=1+(int)(rnd()%(unsigned)K);
      if(k>m-1) k=m-1;
      /* truncate from a random end */
      if(rnd()&1){ for(int i=0;i<k;i++) remV(); }
      else { /* remove from front: shift */
        for(int i=0;i<k;i++){ int v=P[0]; in[v]=0; for(int j=0;j<6;j++) deg[nb[v][j]]--; for(int j=0;j<m-1;j++) P[j]=P[j+1]; m--; }
      }
      extendAll(1);
      if(m>bm){ bm=m; memcpy(BP,P,sizeof(int)*m); fprintf(stderr,"best %d\n",bm); }
      if(m>before) stall=0; else stall++;
    }
  }
  fprintf(stderr,"FINAL %d runs %lld\n",bm,runs);
  FILE*f=fopen("path.txt","w");
  for(int i=0;i<bm;i++){ int v=BP[i]; fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ); }
  fclose(f);
  return 0;
}
