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
static inline double rndf(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
int inpath[N];
int path[N], cur[N];
int tabu[N];
int L;
int bestL; int best[N];
int savelimit=0;
void save(const char*fn,int*P,int n){
  FILE*f=fopen(fn,"w"); if(!f)return;
  for(int i=0;i<n;i++)fprintf(f,"%d %d %d\n",gx[P[i]],gy[P[i]],gz[P[i]]);
  fclose(f);
}
static inline int canExtend(int e,int v){
  if(inpath[v]>=0)return 0;
  if(tabu[v]>0)return 0;
  for(int k=0;k<6;k++){int w=nbr[v][k]; if(w!=e&&inpath[w]>=0)return 0;}
  return 1;
}
// grow from the end; mode: 0 random, 1 warnsdorff(min free nbrs), 2 warnsdorff with noise
void grow(int mode){
  while(1){
    int e=path[L-1];
    int cand[6],score[6],nc=0;
    for(int k=0;k<6;k++){int w=nbr[e][k]; if(canExtend(e,w)){cand[nc]=w;
        if(mode==0)score[nc]=0;
        else{int s=0; for(int j=0;j<6;j++){int u=nbr[w][j]; if(u!=e&&inpath[u]<0&&tabu[u]==0)s++;} score[nc]=s;}
        nc++;}}
    if(nc==0)break;
    int pick=0;
    if(mode==0){pick=rndi(nc);}
    else if(mode==1){int bs=score[0];for(int i=1;i<nc;i++)if(score[i]<bs){bs=score[i];pick=i;}}
    else{ // noisy warnsdorff
      int besti=-1,bs=100;
      for(int i=0;i<nc;i++){if(score[i]<bs){bs=score[i];besti=i;}}
      if(rndf()<0.8)pick=besti; else pick=rndi(nc);
    }
    int v=cand[pick];
    inpath[v]=L; path[L++]=v;
  }
}
void clearPath(){for(int i=0;i<L;i++)inpath[path[i]]=-1;L=0;}
int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z); gx[v]=x;gy[v]=y;gz[v]=z;
    nbr[v][0]=idx((x+1)%NX,y,z); nbr[v][1]=idx((x+NX-1)%NX,y,z);
    nbr[v][2]=idx(x,(y+1)%NY,z); nbr[v][3]=idx(x,(y+NY-1)%NY,z);
    nbr[v][4]=idx(x,y,(z+1)%NZ); nbr[v][5]=idx(x,y,(z+NZ-1)%NZ);
  }
  long iters = argc>1?atol(argv[1]):1000000;
  int mode = argc>2?atoi(argv[2]):2;
  int maxcut = argc>3?atoi(argv[3]):12;
  int tabut = argc>4?atoi(argv[4]):3;
  memset(inpath,-1,sizeof(int)*N); memset(tabu,0,sizeof(int)*N);
  L=0;
  // init
  int start=rndi(N); path[L++]=start; inpath[start]=0; grow(mode);
  bestL=L; memcpy(best,path,sizeof(int)*L);
  save("/work/c/ils_best.txt",best,bestL);
  int acc=0;
  for(long it=0;it<iters;it++){
    // pick cut
    int cut;
    if(rndf()<0.5){ int k=1+rndi(maxcut); cut = L-1-k; if(cut<0)cut=0; }
    else cut = rndi(L);
    // remove suffix after cut
    for(int i=cut+1;i<L;i++){inpath[path[i]]=-1; tabu[path[i]]=1+rndi(tabut);}
    L=cut+1;
    grow(mode);
    // decay tabu
    if(it%1==0){/*handled by counter? use simple decrement*/}
    for(int i=0;i<N;i++) if(tabu[i]>0)tabu[i]--;
    if(L>=bestL){ if(L>bestL){bestL=L;memcpy(best,path,sizeof(int)*L);save("/work/c/ils_best.txt",best,bestL);} acc++; }
    else {
      // revert
      clearPath(); memcpy(path,best,sizeof(int)*bestL); L=bestL; for(int i=0;i<L;i++)inpath[path[i]]=i;
    }
  }
  printf("ILS best %d (acc %d)\n",bestL,acc);
  return 0;
}
