#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
int idx(int x,int y,int z){return x*NY*NZ+y*NZ+z;}
int nb[N][6];
int inpath[N], blocked[N], path[N];
int best, bestpath[N];
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int main(int argc,char**argv){
  int mode = argc>1?atoi(argv[1]):0;
  int iters = argc>2?atoi(argv[2]):100000;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z); nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z); nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ); nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
  best=0;
  for(int it=0; it<iters; it++){
    memset(inpath,0,sizeof(inpath)); memset(blocked,0,sizeof(blocked));
    int len=0;
    int start = (int)(rnd()%N);
    int v=start; path[len++]=v; inpath[v]=1;
    for(int k=0;k<6;k++) blocked[nb[v][k]]++;
    while(1){
      int cand[6],nc=0;
      for(int k=0;k<6;k++){int w=nb[v][k]; if(!inpath[w]&&blocked[w]==1) cand[nc++]=w;}
      if(!nc) break;
      int pick=-1;
      if(mode==0){ pick=cand[rnd()%nc]; }
      else {
        // warnsdorff: minimize free neighbor count of candidate
        int bs=1<<30;
        for(int t=0;t<nc;t++){
          int w=cand[t], f=0;
          for(int k=0;k<6;k++){int u=nb[w][k]; if(!inpath[u]&&u!=v&&blocked[u]==0) f++;}
          int sc = (mode==1)? f : -f;
          if(sc<bs){bs=sc;pick=w;}
        }
      }
      int w=pick;
      path[len++]=w; inpath[w]=1;
      for(int k=0;k<6;k++) blocked[nb[w][k]]++;
      v=w;
    }
    if(len>best){best=len; memcpy(bestpath,path,sizeof(int)*len);
      printf("it %d best %d\n",it,best); fflush(stdout);}
  }
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<best;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}
  fclose(f);
  printf("FINAL %d\n",best);
  return 0;
}
