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
static int in[N], deg[N], cnt2[N];
static int size_;
static int bestS[N], bestSize, bestComp;
static int curS[N];

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return (unsigned)(rngstate>>11); }
static inline double rndd(void){ return (rnd()&0xFFFFFF)/16777216.0; }
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }

void build(void){
  int x,y,z;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=idx(x,y,z), m=0;
    nb[v][m++]=idx((x+1)%NX,y,z);
    nb[v][m++]=idx((x+NX-1)%NX,y,z);
    nb[v][m++]=idx(x,(y+1)%NY,z);
    nb[v][m++]=idx(x,(y+NY-1)%NY,z);
    nb[v][m++]=idx(x,y,(z+1)%NZ);
    nb[v][m++]=idx(x,y,(z+NZ-1)%NZ);
  }
}

static inline void doAdd(int v){
  int k,j; in[v]=1; size_++;
  for(k=0;k<6;k++){ int u=nb[v][k]; deg[u]++;
    if(in[u]&&deg[u]==2){ for(j=0;j<6;j++) cnt2[nb[u][j]]++; }
  }
}
static inline void doRem(int v){
  int k,j; in[v]=0; size_--;
  for(k=0;k<6;k++){ int u=nb[v][k]; deg[u]--;
    if(in[u]&&deg[u]==1){ for(j=0;j<6;j++) cnt2[nb[u][j]]--; }
  }
}
static inline int feasibleAdd(int v){ return (!in[v]) && deg[v]<=2 && cnt2[v]==0; }

// count components of G[S]
int comps(int *S){
  static int seen[N]; static int stack[N];
  int c=0;
  memset(seen,0,sizeof(seen));
  for(int v=0;v<N;v++) if(S[v]&&!seen[v]){
    c++; int sp=0; stack[sp++]=v; seen[v]=1;
    while(sp){ int u=stack[--sp];
      for(int k=0;k<6;k++){ int w=nb[u][k]; if(S[w]&&!seen[w]){ seen[w]=1; stack[sp++]=w; } }
    }
  }
  return c;
}

int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 10.0;
  long long seed = argc>2? atoll(argv[2]) : 12345;
  int initmode = argc>3? atoi(argv[3]) : 0;
  rngstate = 88172645463325252ULL ^ (unsigned long long)(seed*2654435761u+1234567u);
  build();
  bestSize=0; bestComp=0;
  memset(bestS,0,sizeof(bestS));
  clock_t t0=clock();
  long long builds=0, iters=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>timelimit) break;
    // fresh start
    memset(in,0,sizeof(in)); memset(deg,0,sizeof(deg)); memset(cnt2,0,sizeof(cnt2));
    size_=0;
    if(initmode==1){
      // 252 construction: y+z even -> all x
      for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++)
        if(((y+z)&1)==0){ int v=idx(x,y,z); if(feasibleAdd(v)) doAdd(v); }
    }
    // greedy random completion
    int changed=1;
    while(changed){
      changed=0;
      int cand[N], nc=0;
      for(int v=0;v<N;v++) if(feasibleAdd(v)) cand[nc++]=v;
      while(nc>0){
        int i=rnd()%nc; int v=cand[i]; cand[i]=cand[--nc];
        if(feasibleAdd(v)){ doAdd(v); changed=1; }
      }
    }
    builds++;
    if(size_>bestSize){ bestSize=size_; memcpy(bestS,in,sizeof(in)); }
    // iterated local search
    long long stall=0;
    while(stall<100000){
      double el2=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el2>timelimit) break;
      // pick perturbation
      double r=rndd();
      if(r<0.6){
        // forced add of a vertex with deg<=2, then remove violators
        int cand[N],nc=0;
        for(int v=0;v<N;v++) if(!in[v]&&deg[v]<=2) cand[nc++]=v;
        if(nc==0){ // remove a random vertex
          int c2[N],m=0; for(int v=0;v<N;v++) if(in[v]) c2[m++]=v;
          if(m) doRem(c2[rnd()%m]);
          continue;
        }
        int v=cand[rnd()%nc];
        doAdd(v);
        // remove violating neighbors (deg 3)
        for(int k=0;k<6;k++){ int u=nb[v][k]; if(in[u]&&deg[u]>=3) doRem(u); }
      } else if(r<0.85){
        // remove 1 random S vertex
        int c2[N],m=0; for(int v=0;v<N;v++) if(in[v]) c2[m++]=v;
        if(m) doRem(c2[rnd()%m]);
      } else {
        // remove 2 random
        for(int t=0;t<2;t++){ int c2[N],m=0; for(int v=0;v<N;v++) if(in[v]) c2[m++]=v; if(m) doRem(c2[rnd()%m]); }
      }
      // greedy completion (random order)
      int ch=1;
      while(ch){
        ch=0;
        int cand[N],nc=0;
        for(int v=0;v<N;v++) if(feasibleAdd(v)) cand[nc++]=v;
        while(nc>0){
          int i=rnd()%nc; int v=cand[i]; cand[i]=cand[--nc];
          if(feasibleAdd(v)){ doAdd(v); ch=1; }
        }
      }
      iters++;
      if(size_>bestSize){
        bestSize=size_; memcpy(bestS,in,sizeof(in));
        printf("best %d (build %lld iter %lld)\n",bestSize,builds,iters); fflush(stdout);
      } else if(size_==bestSize){ stall++; } else stall+=10;
    }
  }
  int comp=comps(bestS);
  printf("FINAL best %d comps %d builds %lld iters %lld\n",bestSize,comp,builds,iters);
  FILE*f=fopen("best_set.txt","w");
  for(int v=0;v<N;v++) if(bestS[v]){ int x=v/(NY*NZ), y=(v/NZ)%NY, z=v%NZ; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
  return 0;
}
