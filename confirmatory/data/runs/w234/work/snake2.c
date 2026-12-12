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

/* count valid continuations for a candidate w (not yet added) */
static inline int lookahead(int w,int e){
  /* temporarily add w */
  inpath[w]=1; for(int k=0;k<6;k++) cnt[adj[w][k]]++;
  int n=0;
  for(int k=0;k<6;k++){ int u=adj[w][k]; if(!inpath[u] && cnt[u]==1) n++; }
  inpath[w]=0; for(int k=0;k<6;k++) cnt[adj[w][k]]--;
  return n;
}

static int mode=0;

void grow(void){
  int ca[6],cb[6];
  for(;;){
    int na=cands(path[0],ca), nb=cands(path[plen-1],cb);
    if(na==0 && nb==0) break;
    int useFront;
    if(na==0) useFront=0;
    else if(nb==0) useFront=1;
    else useFront = rndi(2);
    int *arr; int n; int e;
    if(useFront){arr=ca;n=na;e=path[0];} else {arr=cb;n=nb;e=path[plen-1];}
    int pick;
    if(n==1) pick=arr[0];
    else if(mode==0) pick=arr[rndi(n)];
    else {
      /* randomized lookahead: choose min continuation count (Warnsdorff) with tie randomness */
      int bestv=99, bi=0, ties=0;
      for(int i=0;i<n;i++){ int L=lookahead(arr[i],e); if(L<bestv){bestv=L;bi=i;ties=1;} else if(L==bestv){ties++; if(rndi(ties)==0) bi=i;} }
      pick=arr[bi];
    }
    if(useFront){
      memmove(path+1,path,sizeof(int)*plen); plen++;
      path[0]=pick; inpath[pick]=1; for(int k=0;k<6;k++) cnt[adj[pick][k]]++;
    } else addv(pick);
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

void clearall(void){
  for(int i=0;i<plen;i++) inpath[path[i]]=0;
  for(int v=0;v<NV;v++) cnt[v]=0;
  plen=0;
}

int main(int argc,char**argv){
  double tmax = argc>1?atof(argv[1]):10.0;
  mode = argc>2?atoi(argv[2]):1;
  rngs ^= (unsigned long long)time(NULL)*2654435761ULL ^ ((unsigned long long)getpid()<<17);
  build();
  clock_t t0=clock();
  clearall(); addv(rndi(NV)); grow(); savebest();
  int curlen=plen;
  long iters=0, sincebest=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tmax){
    iters++;
    if(sincebest>20000 || plen<8){
      clearall(); addv(rndi(NV)); grow(); curlen=plen; sincebest=0;
      continue;
    }
    /* perturb: truncate t1 from front, t2 from back */
    int t1 = rndi(3)? 0 : 1+rndi(rndi(2)?6:30);
    int t2 = 1+rndi(rndi(2)?6:30);
    if(t1+t2 >= plen){ t1=0; t2=1+rndi(plen/2+1); if(t2>=plen) t2=plen-1; }
    for(int i=0;i<t1 && plen>1;i++) popfront();
    for(int i=0;i<t2 && plen>1;i++) popv();
    grow();
    if(plen>=curlen){ curlen=plen; if(plen>blen){ savebest(); sincebest=0; } }
    else { sincebest++; }
  }
  printf("blen=%d iters=%ld\n",blen,iters);
  return 0;
}
