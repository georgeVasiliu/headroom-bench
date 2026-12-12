#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
int nb[N][6];
static inline int idx(int x,int y,int z){return x+7*y+56*z;}
void build(void){
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%7,y,z); nb[v][k++]=idx((x+6)%7,y,z);
    nb[v][k++]=idx(x,(y+1)%8,z); nb[v][k++]=idx(x,(y+7)%8,z);
    nb[v][k++]=idx(x,y,(z+1)%9); nb[v][k++]=idx(x,y,(z+8)%9);
  }
}
unsigned char inpath[N];
int path[N]; int plen;
static inline int deg_in_path(int c){int d=0;for(int i=0;i<6;i++) d+=inpath[nb[c][i]];return d;}
static inline int count_cands(int v){int n=0;for(int i=0;i<6;i++){int c=nb[v][i]; if(!inpath[c]&&deg_in_path(c)==1)n++;}return n;}
int cands[6],nc;
int best=0; int bestpath[N];
long long nodes=0, nodelimit=0;
int POL;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
void save(void){
  FILE*f=fopen("best_dfs.txt","w");
  for(int i=0;i<best;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v%7,(v/7)%8,v/56);}
  fclose(f);
}
/* DFS: path[0..plen-1]. ends: path[0], path[plen-1] */
void dfs(void){
  if(plen>best){best=plen;memcpy(bestpath,path,best*4);save();}
  if(nodes++>nodelimit) return;
  int a=path[0], b=path[plen-1];
  int ca[6],na=0, cb[6],nb2=0;
  for(int i=0;i<6;i++){int c=nb[a][i]; if(!inpath[c]&&deg_in_path(c)==1) ca[na++]=c;}
  if(plen>1) for(int i=0;i<6;i++){int c=nb[b][i]; if(!inpath[c]&&deg_in_path(c)==1) cb[nb2++]=c;}
  if(na==0&&nb2==0) return;
  /* order ends: fewer candidates first */
  int first=0; if(nb2<na) first=1;
  for(int e=0;e<2;e++){
    int end = (e==0)?first:1-first;
    int *cc = end? cb : ca; int n = end? nb2 : na;
    if(n==0) continue;
    /* random permutation */
    for(int i=n-1;i>0;i--){int j=rnd(i+1);int t=cc[i];cc[i]=cc[j];cc[j]=t;}
    for(int i=0;i<n;i++){
      int c=cc[i]; inpath[c]=1;
      if(end){ path[plen++]=c; dfs(); plen--; }
      else { memmove(path+1,path,plen*4); path[0]=c; plen++; dfs(); plen--; memmove(path,path+1,plen*4); }
      inpath[c]=0;
      if(nodes>nodelimit) return;
    }
  }
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10.0; nodelimit=argc>2?atoll(argv[2]):20000;
  if(argc>3) rs=atoll(argv[3])*2654435761ULL+7;
  build(); clock_t t0=clock(); long long restarts=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    memset(inpath,0,sizeof inpath); plen=1; path[0]=rnd(N); inpath[path[0]]=1; nodes=0;
    dfs(); restarts++;
    if((restarts%50)==0){ printf("r %lld best %d t %.1f\n",restarts,best,(double)(clock()-t0)/CLOCKS_PER_SEC);fflush(stdout);}
  }
  printf("final %d restarts %lld\n",best,restarts);
  return 0;
}
