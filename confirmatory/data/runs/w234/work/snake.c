#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int adj[NV][6];
static int cnt[NV], inpath[NV];
static int path[NV], plen;
static int best[NV], blen=0;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n);}

static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

void build(void){
  int nb[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z);
    for(int k=0;k<6;k++){
      int a=(x+nb[k][0]+NX)%NX, b=(y+nb[k][1]+NY)%NY, c=(z+nb[k][2]+NZ)%NZ;
      adj[v][k]=vid(a,b,c);
    }
  }
}

static inline void addv(int v){ path[plen++]=v; inpath[v]=1; for(int k=0;k<6;k++) cnt[adj[v][k]]++; }
static inline void popv(void){ int v=path[--plen]; inpath[v]=0; for(int k=0;k<6;k++) cnt[adj[v][k]]--; }
static inline void popfront(void){ int v=path[0]; inpath[v]=0; for(int k=0;k<6;k++) cnt[adj[v][k]]--; memmove(path,path+1,sizeof(int)*(plen-1)); plen--; }

static inline int cands(int e,int *out){
  int n=0;
  for(int k=0;k<6;k++){ int w=adj[e][k]; if(!inpath[w] && cnt[w]==1) out[n++]=w; }
  return n;
}

void grow(void){
  int ca[6],cb[6];
  for(;;){
    int na=cands(path[0],ca), nb=cands(path[plen-1],cb);
    if(na==0 && nb==0) break;
    int useFront;
    if(na==0) useFront=0;
    else if(nb==0) useFront=1;
    else useFront = rndi(2);
    if(useFront){
      int w=ca[rndi(na)];
      memmove(path+1,path,sizeof(int)*plen); plen++;
      path[0]=w; inpath[w]=1; for(int k=0;k<6;k++) cnt[adj[w][k]]++;
    } else {
      addv(cb[rndi(nb)]);
    }
  }
}

void savebest(void){
  memcpy(best,path,sizeof(int)*plen); blen=plen;
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<blen;i++){
    int v=best[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  double tmax = argc>1?atof(argv[1]):10.0;
  rngs ^= (unsigned long long)time(NULL)*2654435761ULL;
  build();
  clock_t t0=clock();
  plen=0; memset(cnt,0,sizeof cnt); memset(inpath,0,sizeof inpath);
  addv(rndi(NV));
  grow();
  savebest();
  long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tmax){
    iters++;
    // choose truncation
    if(rndi(100)<3 || plen<5){
      // restart
      for(int i=0;i<plen;i++){ inpath[path[i]]=0; }
      for(int v=0;v<NV;v++) cnt[v]=0;
      plen=0;
      addv(rndi(NV));
    } else {
      int t = 1 + rndi(rndi(2)? 8 : 40);
      if(t>=plen) t=plen-1;
      if(rndi(2)){
        for(int i=0;i<t;i++) popv();
      } else {
        for(int i=0;i<t;i++) popfront();
      }
    }
    grow();
    if(plen>blen) savebest();
  }
  printf("blen=%d iters=%ld\n",blen,iters);
  return 0;
}
