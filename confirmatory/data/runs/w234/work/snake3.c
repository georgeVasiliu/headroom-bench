#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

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
static inline int lookahead(int w){
  inpath[w]=1; for(int k=0;k<6;k++) cnt[adj[w][k]]++;
  int n=0;
  for(int k=0;k<6;k++){ int u=adj[w][k]; if(!inpath[u] && cnt[u]==1) n++; }
  inpath[w]=0; for(int k=0;k<6;k++) cnt[adj[w][k]]--;
  return n;
}

static int mode=1; /* 0 random, 1 warnsdorff */
static int maxrot=60;

/* rotate so that front changes: requires path[0] adjacent to path[i], i>=2 */
static void rot_front(int i){
  /* reverse prefix 0..i-1 */
  for(int a=0,b=i-1;a<b;a++,b--){int t=path[a];path[a]=path[b];path[b]=t;}
}
static void rot_back(int i){
  /* reverse suffix i+1..plen-1 */
  for(int a=i+1,b=plen-1;a<b;a++,b--){int t=path[a];path[a]=path[b];path[b]=t;}
}

static int onpath_adj(int v){ /* count of neighbors of v in path */
  int c=0; for(int k=0;k<6;k++) if(inpath[adj[v][k]]) c++; return c;
}

static void grow(void){
  int rot=0;
  int ca[6],cb[6];
  for(;;){
    int na=cands(path[0],ca), nb=cands(path[plen-1],cb);
    if(na||nb){
      rot=0;
      int useFront;
      if(!na) useFront=0; else if(!nb) useFront=1; else useFront=rndi(2);
      int *arr; int n;
      if(useFront){arr=ca;n=na;} else {arr=cb;n=nb;}
      int pick;
      if(n==1) pick=arr[0];
      else if(mode==0) pick=arr[rndi(n)];
      else {
        int bv=99,bi=0,ties=0;
        for(int i2=0;i2<n;i2++){int L=lookahead(arr[i2]); if(L<bv){bv=L;bi=i2;ties=1;} else if(L==bv){ties++; if(rndi(ties)==0) bi=i2;}}
        pick=arr[bi];
      }
      if(useFront){
        memmove(path+1,path,sizeof(int)*plen); plen++;
        path[0]=pick; inpath[pick]=1; for(int k=0;k<6;k++) cnt[adj[pick][k]]++;
      } else addv(pick);
      continue;
    }
    if(rot>maxrot) break;
    /* rotation options */
    int opts[2*NV], no=0;
    int f=path[0], b=path[plen-1];
    for(int i=2;i<=plen-3;i++){
      if(onpath_adj(f)&&0) {}
    }
    /* front rotations: i>=2, adj(path[0],path[i]) */
    for(int i=2;i<plen-1;i++){
      for(int k=0;k<6;k++) if(adj[f][k]==path[i]){ opts[no++]=i; break; }
    }
    int base=no;
    for(int i=1;i<plen-2;i++){
      for(int k=0;k<6;k++) if(adj[b][k]==path[i]){ opts[no++]=plen+i; break; } /* encode back */
    }
    if(no==0) break;
    int c=opts[rndi(no)];
    if(c<base) rot_front(c); else rot_back(c-plen);
    rot++;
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
  if(argc>2) mode=atoi(argv[2]);
  if(argc>3) maxrot=atoi(argv[3]);
  rngs ^= (unsigned long long)time(NULL)*2654435761ULL ^ ((unsigned long long)getpid()<<17);
  build();
  clock_t t0=clock();
  clearall(); addv(rndi(NV)); grow(); savebest();
  int curlen=plen;
  long iters=0, sincebest=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tmax){
    iters++;
    if(sincebest>30000 || plen<8){
      clearall(); addv(rndi(NV)); grow(); curlen=plen; sincebest=0;
      continue;
    }
    int t1 = rndi(3)? 0 : 1+rndi(rndi(2)?6:40);
    int t2 = 1+rndi(rndi(2)?6:40);
    if(t1+t2 >= plen){ t1=0; t2=1+rndi(plen/2+1); if(t2>=plen) t2=plen-1; }
    for(int i=0;i<t1 && plen>1;i++) popfront();
    for(int i=0;i<t2 && plen>1;i++) popv();
    grow();
    if(plen>=curlen){ curlen=plen; if(plen>blen){ savebest(); sincebest=0; } }
    else sincebest++;
  }
  printf("blen=%d iters=%ld\n",blen,iters);
  return 0;
}
