#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int NX,NY,NZ,NV;
static int *adj; static int D=6;
#define A(v,k) adj[(v)*D+(k)]
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
int *pos; int *path, *best;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
void build(){NV=NX*NY*NZ;adj=malloc(sizeof(int)*NV*6);
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){int v=vid(x,y,z),d=0;
    A(v,d++)=vid((x+1)%NX,y,z);A(v,d++)=vid((x+NX-1)%NX,y,z);
    A(v,d++)=vid(x,(y+1)%NY,z);A(v,d++)=vid(x,(y+NY-1)%NY,z);
    A(v,d++)=vid(x,y,(z+1)%NZ);A(v,d++)=vid(x,y,(z+NZ-1)%NZ);}}
int cand[6],sc[6];
int extend(int len,int mode,int noise){ // noise: 0 pure min-score, 100 pure random
  int cur=path[len-1];
  while(1){int nc=0;
    for(int k=0;k<6;k++){int w=A(cur,k);if(pos[w]>=0)continue;int vis=0;
      for(int j=0;j<6;j++)if(pos[A(w,j)]>=0)vis++;
      if(vis==1)cand[nc++]=w;}
    if(nc==0)break;
    int pick;
    if(mode==0||nc==1) pick=cand[rndi(nc)];
    else{
      int bs=1000000;
      for(int i=0;i<nc;i++){int w=cand[i],c=0;
        for(int k=0;k<6;k++){int u=A(w,k);if(pos[u]>=0)continue;int vis=0;
          for(int j=0;j<6;j++)if(pos[A(u,j)]>=0)vis++;if(vis==0)c++;}
        sc[i]=c;if(c<bs)bs=c;}
      // pick min with prob (100-noise)%, else random
      if(rndi(100)<noise){pick=cand[rndi(nc)];}
      else{int cnt=0;for(int i=0;i<nc;i++)if(sc[i]==bs)cnt++;int r=rndi(cnt);pick=-1;
        for(int i=0;i<nc;i++)if(sc[i]==bs){if(r==0){pick=cand[i];break;}r--;}}
    }
    pos[pick]=len;path[len++]=pick;cur=pick;}
  return len;}
void saveBest(int len){FILE*f=fopen("best.txt","w");
  for(int i=0;i<len;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}fclose(f);}
int main(int argc,char**argv){
  NX=atoi(argv[1]);NY=atoi(argv[2]);NZ=atoi(argv[3]);long iters=atol(argv[4]);
  rs=strtoull(argv[5],0,10)*2654435761ULL+1234567ULL;if(!rs)rs=1;
  int mode=atoi(argv[6]);int noise=atoi(argv[7]);
  build();pos=malloc(sizeof(int)*NV);path=malloc(sizeof(int)*NV);best=malloc(sizeof(int)*NV);
  for(int i=0;i<NV;i++)pos[i]=-1;
  int bestm=0;
  for(int t=0;t<50;t++){for(int i=0;i<NV;i++)pos[i]=-1;int s=rndi(NV);path[0]=s;pos[s]=0;
    int L=extend(1,mode,noise);if(L>bestm){bestm=L;memcpy(best,path,sizeof(int)*L);}}
  saveBest(bestm);fprintf(stderr,"init %d\n",bestm);
  int curm=bestm;memcpy(path,best,sizeof(int)*bestm);
  for(long it=0;it<iters;it++){
    int L=1+rndi(curm>2?curm/2:1);int cut=curm-1-L;if(cut<0)cut=0;
    for(int i=cut+1;i<curm;i++)pos[path[i]]=-1;
    curm=cut+1;
    int newm=extend(curm,mode,noise);
    curm=newm;
    if(newm>bestm){bestm=newm;memcpy(best,path,sizeof(int)*bestm);saveBest(bestm);fprintf(stderr,"it %ld best %d\n",it,bestm);}
    if((it%5000)==4999){ // restart from best
      for(int i=0;i<curm;i++)pos[path[i]]=-1;
      memcpy(path,best,sizeof(int)*bestm);for(int i=0;i<bestm;i++)pos[best[i]]=i;curm=bestm;}
  }
  printf("best %d\n",bestm);return 0;}
