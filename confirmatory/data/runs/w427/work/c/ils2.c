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
int path[N], tmp[N];
int tabu[N];
int L;
int bestL; int best[N];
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
int noisePct=20;
void grow(){ // grow at both ends, randomized-warnsdorff
  while(1){
    int cand[12],score[12],nc=0;
    // end 0: path[0], end 1: path[L-1]
    for(int s=0;s<2;s++){
      int e = s?path[L-1]:path[0];
      for(int k=0;k<6;k++){int w=nbr[e][k]; if(canExtend(e,w)){
        int sc=0; for(int j=0;j<6;j++){int u=nbr[w][j]; if(u!=e&&inpath[u]<0&&tabu[u]==0)sc++;}
        cand[nc]=w;score[nc]=sc*2+s;nc++;}}
    }
    if(nc==0)break;
    int pick=-1;
    if(rndi(100)<noisePct){ pick=rndi(nc); }
    else{ int bs=100000; for(int i=0;i<nc;i++) if(score[i]<bs){bs=score[i];pick=i;} }
    int v=cand[pick];
    if(v==path[0]||inpath[v]>=0)continue;
    // check which end it extends
    int e0=path[0], e1=path[L-1];
    int isEnd0=0,isEnd1=0;
    for(int k=0;k<6;k++){if(nbr[v][k]==e0)isEnd0=1; if(nbr[v][k]==e1)isEnd1=1;}
    if(isEnd1 && !(isEnd0 && L>1)){ inpath[v]=L; path[L++]=v; }
    else if(isEnd0){ // prepend
      memmove(path+1,path,L*sizeof(int)); for(int i=0;i<=L;i++) inpath[path[i]]=i; inpath[v]=0; path[0]=v; L++;
    } else { inpath[v]=L; path[L++]=v; }
  }
}
int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z); gx[v]=x;gy[v]=y;gz[v]=z;
    nbr[v][0]=idx((x+1)%NX,y,z); nbr[v][1]=idx((x+NX-1)%NX,y,z);
    nbr[v][2]=idx(x,(y+1)%NY,z); nbr[v][3]=idx(x,(y+NY-1)%NY,z);
    nbr[v][4]=idx(x,y,(z+1)%NZ); nbr[v][5]=idx(x,y,(z+NZ-1)%NZ);
  }
  long iters = argc>1?atol(argv[1]):1000000;
  int maxcut = argc>2?atoi(argv[2]):6;
  int tabut = argc>3?atoi(argv[3]):2;
  noisePct = argc>4?atoi(argv[4]):20;
  int kickEvery = argc>5?atoi(argv[5]):20000;
  memset(inpath,-1,sizeof(int)*N); memset(tabu,0,sizeof(int)*N);
  L=0;
  int start=rndi(N); path[L++]=start; inpath[start]=0; grow();
  bestL=L; memcpy(best,path,sizeof(int)*L); save("/work/c/ils2_best.txt",best,bestL);
  long lastImp=0; long acc=0;
  for(long it=0;it<iters;it++){
    memcpy(tmp,path,sizeof(int)*L); int L0=L;
    int cut;
    if(rndi(100)<85){ int k=1+rndi(maxcut); cut = L-1-k; if(cut<0)cut=0; }
    else cut = rndi(L);
    for(int i=cut+1;i<L;i++){inpath[path[i]]=-1; tabu[path[i]]=1+rndi(tabut);}
    L=cut+1;
    grow();
    for(int i=0;i<N;i++) if(tabu[i]>0)tabu[i]--;
    if(L>=L0){ acc++;
      if(L>bestL){bestL=L;memcpy(best,path,sizeof(int)*L);save("/work/c/ils2_best.txt",best,bestL);lastImp=it;}
    } else {
      L=L0; memcpy(path,tmp,sizeof(int)*L0); for(int i=0;i<L;i++)inpath[path[i]]=i;
    }
    if(it-lastImp>kickEvery){
      // kick: restart from best, big cut
      L=bestL; memcpy(path,best,sizeof(int)*bestL); for(int i=0;i<L;i++)inpath[path[i]]=i;
      int cut2=rndi(L/2+1);
      for(int i=cut2;i<L;i++){inpath[path[i]]=-1; tabu[path[i]]=1+rndi(4);}
      L=cut2; grow();
      if(L>bestL){bestL=L;memcpy(best,path,sizeof(int)*L);save("/work/c/ils2_best.txt",best,bestL);}
      lastImp=it;
    }
  }
  printf("ILS2 best %d\n",bestL);
  return 0;
}
