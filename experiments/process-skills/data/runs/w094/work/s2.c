#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int NX,NY,NZ,NV;
static int *adj;
#define A(v,k) adj[(v)*6+(k)]
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
int *pos; int *path, *best, *tmp;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
void build(){NV=NX*NY*NZ;adj=malloc(sizeof(int)*NV*6);
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){int v=vid(x,y,z),d=0;
    A(v,d++)=vid((x+1)%NX,y,z);A(v,d++)=vid((x+NX-1)%NX,y,z);
    A(v,d++)=vid(x,(y+1)%NY,z);A(v,d++)=vid(x,(y+NY-1)%NY,z);
    A(v,d++)=vid(x,y,(z+1)%NZ);A(v,d++)=vid(x,y,(z+NZ-1)%NZ);}}
int cand[6],sc[6];
static inline int freecnt(int w){
  int c=0;
  for(int k=0;k<6;k++){int u=A(w,k);if(pos[u]>=0)continue;int vis=0;
    for(int j=0;j<6;j++)if(pos[A(u,j)]>=0)vis++;
    if(vis==0)c++;}
  return c;}
// greedy from path[0..len-1]; returns new len. randpick: prob(100) of pure random choice
int extend(int len,int randpick){
  int cur=path[len-1];
  while(1){int nc=0;
    for(int k=0;k<6;k++){int w=A(cur,k);if(pos[w]>=0)continue;int vis=0;
      for(int j=0;j<6;j++)if(pos[A(w,j)]>=0)vis++;
      if(vis==1)cand[nc++]=w;}
    if(nc==0)break;
    int pick;
    if(nc==1)pick=cand[0];
    else if(randpick&&rndi(100)<randpick) pick=cand[rndi(nc)];
    else{int bs=1<<30;
      for(int i=0;i<nc;i++){sc[i]=freecnt(cand[i]);if(sc[i]<bs)bs=sc[i];}
      int cnt=0;for(int i=0;i<nc;i++)if(sc[i]==bs)cnt++;
      int r=rndi(cnt);pick=-1;
      for(int i=0;i<nc;i++)if(sc[i]==bs){if(r==0){pick=cand[i];break;}r--;}}
    pos[pick]=len;path[len++]=pick;cur=pick;}
  return len;}
void saveBest(int len){FILE*f=fopen("best.txt","w");
  for(int i=0;i<len;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}fclose(f);}
int main(int argc,char**argv){
  NX=atoi(argv[1]);NY=atoi(argv[2]);NZ=atoi(argv[3]);
  double tlim=argc>4?atof(argv[4]):10.0;
  rs=strtoull(argv[5],0,10)*2654435761ULL+1234567ULL;if(!rs)rs=1;
  int T=argc>6?atoi(argv[6]):8;
  int rp=argc>7?atoi(argv[7]):0;
  build();pos=malloc(sizeof(int)*NV);path=malloc(sizeof(int)*NV);
  best=malloc(sizeof(int)*NV);tmp=malloc(sizeof(int)*NV);
  for(int i=0;i<NV;i++)pos[i]=-1;
  int bestm=0;
  clock_t t0=clock();
  // multistart init
  while((double)(clock()-t0)/CLOCKS_PER_SEC<0.05*tlim){
    for(int i=0;i<NV;i++)pos[i]=-1;
    int s=rndi(NV);path[0]=s;pos[s]=0;
    int L=extend(1,rp);
    if(L>bestm){bestm=L;memcpy(best,path,sizeof(int)*L);}
  }
  saveBest(bestm);fprintf(stderr,"init %d\n",bestm);
  int curm=bestm;memcpy(path,best,sizeof(int)*bestm);
  long it=0,fail=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    it++;
    // choose cut
    int maxrem = curm-1; if(maxrem<1)maxrem=1;
    int rem = 1+rndi(maxrem);
    if(fail>50) rem = 1+rndi(maxrem);
    int cut=curm-1-rem; if(cut<0)cut=0;
    int base=cut+1;
    // T completions
    int bestL=-1;
    for(int t=0;t<T;t++){
      for(int i=base;i<curm;i++)pos[path[i]]=-1;
      int L=extend(base,rp);
      if(L>bestL){bestL=L;memcpy(tmp,path,sizeof(int)*L);}
      for(int i=base;i<L;i++)pos[tmp[i]]=-1;
      // restore path prefix markers: need pos for path[0..base-1] set (they are)
    }
    if(bestL>bestm){bestm=bestL;memcpy(best,tmp,sizeof(int)*bestm);saveBest(bestm);fprintf(stderr,"it %ld best %d\n",it,bestm);}
    if(bestL>curm){ curm=bestL; memcpy(path,tmp,sizeof(int)*curm);
      for(int i=0;i<curm;i++)pos[path[i]]=i; fail=0;}
    else{ fail++;
      // revert to best
      for(int i=0;i<curm;i++)pos[path[i]]=-1;
      curm=bestm;memcpy(path,best,sizeof(int)*curm);
      for(int i=0;i<curm;i++)pos[path[i]]=i;}
    if(fail>2000){ // full restart
      for(int i=0;i<curm;i++)pos[path[i]]=-1;
      int s=rndi(NV);path[0]=s;pos[s]=0;curm=extend(1,rp);fail=0;
      if(curm>bestm){bestm=curm;memcpy(best,path,sizeof(int)*curm);saveBest(bestm);fprintf(stderr,"rs best %d\n",bestm);}
    }
  }
  printf("best %d iters %ld\n",bestm,it);return 0;}
