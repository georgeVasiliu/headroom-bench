#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
int nbr[N][6];
int gx[N],gy[N],gz[N];
static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static unsigned long long s0=88172645463325252ULL;
static inline unsigned long long rnd(){s0^=s0<<13;s0^=s0>>7;s0^=s0<<17;return s0;}
static inline int rndi(int m){return (int)(rnd()%(unsigned long long)m);}
int inpath[N];
int path[N];
int L;
static inline int canExtend(int e,int v){
  if(inpath[v]>=0)return 0;
  for(int k=0;k<6;k++){int w=nbr[v][k]; if(w!=e&&inpath[w]>=0)return 0;}
  return 1;
}
int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z); gx[v]=x;gy[v]=y;gz[v]=z;
    nbr[v][0]=idx((x+1)%NX,y,z); nbr[v][1]=idx((x+NX-1)%NX,y,z);
    nbr[v][2]=idx(x,(y+1)%NY,z); nbr[v][3]=idx(x,(y+NY-1)%NY,z);
    nbr[v][4]=idx(x,y,(z+1)%NZ); nbr[v][5]=idx(x,y,(z+NZ-1)%NZ);
  }
  int iters = argc>1?atoi(argv[1]):100000;
  int bestL=0; int best[N];
  for(int it=0;it<iters;it++){
    memset(inpath,-1,sizeof(int)*N);
    L=0;
    int start=rndi(N);
    path[L++]=start; inpath[start]=0;
    int front=0,back=0; // grow both ends? keep simple: grow from back
    while(1){
      int e=path[L-1];
      int cand[6],nc=0;
      for(int k=0;k<6;k++){int w=nbr[e][k]; if(canExtend(e,w))cand[nc++]=w;}
      if(nc==0)break;
      int v=cand[rndi(nc)];
      inpath[v]=L; path[L++]=v;
    }
    if(L>bestL){bestL=L;memcpy(best,path,sizeof(int)*L);
      FILE*f=fopen("/work/c/best_greedy.txt","w"); for(int i=0;i<L;i++)fprintf(f,"%d %d %d\n",gx[best[i]],gy[best[i]],gz[best[i]]); fclose(f);
    }
  }
  printf("greedy best %d\n",bestL);
  return 0;
}
