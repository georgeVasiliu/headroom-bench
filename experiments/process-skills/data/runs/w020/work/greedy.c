#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
int X[3]={7,8,9};
int nb[N][6];
static inline int idx(int x,int y,int z){return x+7*y+56*z;}

unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){unsigned long long x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}

int path[N], plen, inpath[N], posn[N];

void build(void){
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%7,y,z); nb[v][k++]=idx((x+6)%7,y,z);
    nb[v][k++]=idx(x,(y+1)%8,z); nb[v][k++]=idx(x,(y+7)%8,z);
    nb[v][k++]=idx(x,y,(z+1)%9); nb[v][k++]=idx(x,y,(z+8)%9);
  }
}

static inline int deg_in_path(int c){int d=0;for(int i=0;i<6;i++) if(inpath[nb[c][i]]) d++;return d;}

int cands[2][6];
int nc[2];

int main(int argc,char**argv){
  double tlim = argc>1?atof(argv[1]):5.0;
  if(argc>2) rngstate = (unsigned long long)atoll(argv[2])*2654435761ULL+12345ULL;
  build();
  clock_t t0=clock();
  int best=0; int bestpath[N];
  long long iters=0;
  while(1){
    iters++;
    if((iters&1023)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break; }
    int start=rnd(N);
    memset(inpath,0,sizeof inpath);
    plen=1; path[0]=start; inpath[start]=1;
    while(1){
      int a=path[0], b=path[plen-1];
      nc[0]=0; nc[1]=0;
      for(int i=0;i<6;i++){int c=nb[a][i]; if(!inpath[c]&&deg_in_path(c)==1) cands[0][nc[0]++]=c;}
      if(plen>1) for(int i=0;i<6;i++){int c=nb[b][i]; if(!inpath[c]&&deg_in_path(c)==1) cands[1][nc[1]++]=c;}
      int e;
      if(nc[0]==0&&nc[1]==0) break;
      if(nc[0]==0) e=1; else if(nc[1]==0) e=0;
      else if(nc[0]<nc[1]) e=0; else if(nc[1]<nc[0]) e=1; else e=rnd(2);
      int c=cands[e][rnd(nc[e])];
      if(e==0){ memmove(path+1,path,plen*sizeof(int)); path[0]=c; }
      else path[plen]=c;
      plen++; inpath[c]=1;
    }
    if(plen>best){best=plen; memcpy(bestpath,path,best*sizeof(int));
      printf("best %d (iter %lld)\n",best,iters); fflush(stdout);
      FILE*f=fopen("best_greedy.txt","w");
      for(int i=0;i<best;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v%7,(v/7)%8,v/56);}
      fclose(f);
    }
  }
  printf("final best %d iters %lld\n",best,iters);
  return 0;
}
