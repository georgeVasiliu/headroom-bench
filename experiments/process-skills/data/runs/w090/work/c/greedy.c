#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int nbr[N][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static int used[N];
static int cnt[N];
static int path[N];

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}

static void addv(int u){used[u]=1;for(int i=0;i<6;i++)cnt[nbr[u][i]]++;}
static void remv(int u){used[u]=0;for(int i=0;i<6;i++)cnt[nbr[u][i]]--;}

int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  int iters = argc>1?atoi(argv[1]):10000;
  if(argc>2) rngstate = (unsigned long long)atoll(argv[2])*2654435761ULL+12345;
  int best=0,bestpath[N];
  for(int it=0;it<iters;it++){
    memset(used,0,sizeof used); memset(cnt,0,sizeof cnt);
    int m=0;
    int start=rnd(N);
    path[m++]=start; addv(start);
    int mode = it%3;
    while(1){
      int e=path[m-1];
      int cand[6],nc=0,bc[6],bn=0;
      for(int i=0;i<6;i++){int w=nbr[e][i];if(!used[w]&&cnt[w]==1)cand[nc++]=w;}
      if(nc==0)break;
      int pick;
      if(mode==0){ // random
        pick=cand[rnd(nc)];
      } else {
        // warnsdorff: minimize free-neighbor count of candidate
        int bv=99;
        for(int i=0;i<nc;i++){
          int w=cand[i],f=0;
          for(int j=0;j<6;j++){int u=nbr[w][j];if(!used[u]&&cnt[u]==0)f++;}
          if(f<bv){bv=f;bn=0;bc[bn++]=w;} else if(f==bv) bc[bn++]=w;
        }
        pick=bc[rnd(bn)];
      }
      path[m++]=pick;addv(pick);
    }
    if(m>best){best=m;memcpy(bestpath,path,sizeof(int)*m);
      printf("iter %d best %d\n",it,best);fflush(stdout);}
  }
  printf("FINAL %d\n",best);
  FILE*f=fopen("/work/best_greedy.txt","w");
  for(int i=0;i<best;i++){int v=bestpath[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
  return 0;
}
