#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
int adj[N][6];
static int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline unsigned rr(unsigned n){return (unsigned)(xr()%n);}
void build(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    adj[v][k++]=idx((x+1)%NX,y,z); adj[v][k++]=idx((x+NX-1)%NX,y,z);
    adj[v][k++]=idx(x,(y+1)%NY,z); adj[v][k++]=idx(x,(y+NY-1)%NY,z);
    adj[v][k++]=idx(x,y,(z+1)%NZ); adj[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}
int onpath[N],blocked[N],cnt0;
int pathbuf[N+4], *path=pathbuf+2;
int lo,hi;
int bestlen=0, bestbuf[N];
long long nodes=0, nodebudget=0;
double tlimit; clock_t t0;

static void save(int len,int lo){
  bestlen=len; memcpy(bestbuf,path+lo,len*sizeof(int));
}
static inline void addv(int v){onpath[v]=1;for(int i=0;i<6;i++){int w=adj[v][i]; if(!onpath[w]&&blocked[w]==0)cnt0--; blocked[w]++;}}
static inline void remv(int v){onpath[v]=0;for(int i=0;i<6;i++){int w=adj[v][i]; blocked[w]--; if(!onpath[w]&&blocked[w]==0)cnt0++;}}

typedef struct{int v;int sc;} C;
static int cmpC(const void*a,const void*b){const C*x=a,*y=b;return x->sc-y->sc;}
static inline int onward(int v){int c=0;for(int i=0;i<6;i++){int w=adj[v][i]; if(!onpath[w]&&blocked[w]==0)c++;}return c;}

void dfs(){
  nodes++;
  int len=hi-lo+1;
  if(len>bestlen){save(len,lo);printf("len %d nodes %lld t %.2f\n",len,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);fflush(stdout);}
  if(nodes>nodebudget) return;
  if(len+cnt0+1<=bestlen) return;
  /* candidates from front and back */
  C cf[6],cb[6]; int nf=0,nb=0;
  for(int i=0;i<6;i++){int w=adj[path[lo]][i]; if(!onpath[w]&&blocked[w]==1){cf[nf].v=w;cf[nf].sc=onward(w);nf++;}}
  for(int i=0;i<6;i++){int w=adj[path[hi]][i]; if(!onpath[w]&&blocked[w]==1){cb[nb].v=w;cb[nb].sc=onward(w);nb++;}}
  if(nf==0&&nb==0) return;
  qsort(cf,nf,sizeof(C),cmpC); qsort(cb,nb,sizeof(C),cmpC);
  /* merge: interleave by score */
  int i=0,j=0;
  while(i<nf||j<nb){
    int useFront;
    if(i>=nf) useFront=0; else if(j>=nb) useFront=1;
    else if(cf[i].sc<cb[j].sc) useFront=1; else if(cb[j].sc<cf[i].sc) useFront=0; else useFront=(int)(rr(2));
    int v;
    if(useFront){v=cf[i++].v; lo--; path[lo]=v; addv(v); dfs(); remv(v); lo++;}
    else {v=cb[j++].v; hi++; path[hi]=v; addv(v); dfs(); remv(v); hi--;}
    if(nodes>nodebudget) return;
  }
}
int main(int argc,char**argv){
  build();
  nodebudget = argc>1?atoll(argv[1]):1000000;
  int restarts = argc>2?atoi(argv[2]):100;
  if(argc>3) rngs = (unsigned long long)atoll(argv[3])*2654435761ULL+12345;
  t0=clock();
  for(int r=0;r<restarts;r++){
    memset(onpath,0,sizeof onpath);memset(blocked,0,sizeof blocked);cnt0=N;
    lo=hi=N/2+2; int s=(int)rr(N); path[lo]=s; onpath[s]=1; cnt0--; for(int i=0;i<6;i++){int w=adj[s][i]; if(blocked[w]==0)cnt0--; blocked[w]++;}
    long long start=nodes; long long save_budget=nodebudget; nodebudget=nodes+(argc>4?atoll(argv[4]):1000000LL);
    dfs();
    printf("restart %d best %d nodes %lld t %.2f\n",r,bestlen,nodes-start,(double)(clock()-t0)/CLOCKS_PER_SEC);
    fflush(stdout);
    FILE*f=fopen("best_dfs.txt","w");
    for(int i=0;i<bestlen;i++){int v=bestbuf[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
  }
  printf("BEST %d\n",bestlen);
  return 0;
}
