#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int NX=7,NY=8,NZ=9,NV;
static int *adj,*pos,*path,*best;
#define A(v,k) adj[(v)*6+(k)]
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
void build(){NV=NX*NY*NZ;adj=malloc(sizeof(int)*NV*6);
 for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){int v=vid(x,y,z),d=0;
  A(v,d++)=vid((x+1)%NX,y,z);A(v,d++)=vid((x+NX-1)%NX,y,z);
  A(v,d++)=vid(x,(y+1)%NY,z);A(v,d++)=vid(x,(y+NY-1)%NY,z);
  A(v,d++)=vid(x,y,(z+1)%NZ);A(v,d++)=vid(x,y,(z+NZ-1)%NZ);}}
int bestm=0;
void saveBest(int len){FILE*f=fopen("best.txt","w");
 for(int i=0;i<len;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}fclose(f);}
int freecnt(int w){int c=0;
 for(int k=0;k<6;k++){int u=A(w,k);if(pos[u]>=0)continue;int vis=0;
  for(int j=0;j<6;j++)if(pos[A(u,j)]>=0)vis++;
  if(vis==0)c++;}
 return c;}
// stack for DFS
int *stCand, *stN, *stIdx, *stFree;
int cbuf[6],cscore[6];
long nodes=0;
int cmp(const void*a,const void*b){return ((int*)a)[0]-((int*)b)[0];}
int main(int argc,char**argv){
 double tlim=atof(argv[1]); rs=strtoull(argv[2],0,10)*2654435761ULL+1234567ULL;if(!rs)rs=1;
 build();pos=malloc(sizeof(int)*NV);path=malloc(sizeof(int)*NV);best=malloc(sizeof(int)*NV);
 stCand=malloc(sizeof(int)*NV*6);stN=malloc(sizeof(int)*NV);stIdx=malloc(sizeof(int)*NV);stFree=malloc(sizeof(int)*NV);
 for(int i=0;i<NV;i++)pos[i]=-1;
 clock_t t0=clock();
 int nround=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
  nround++;
  // random start
  for(int i=0;i<NV;i++)pos[i]=-1;
  int s=rndi(NV); path[0]=s; pos[s]=0;
  int len=1;
  int free_=NV-1-6;
  int level=0;
  // build candidates for level0
  int nc=0; int cur=s;
  for(int k=0;k<6;k++){int w=A(cur,k);if(pos[w]>=0)continue;int vis=0;
    for(int j=0;j<6;j++)if(pos[A(w,j)]>=0)vis++;
    if(vis==1){int sc=freecnt(w);cbuf[nc]=w;cscore[nc]=sc;nc++;}}
  // sort by score
  for(int i=0;i<nc;i++)for(int j=i+1;j<nc;j++)if(cscore[j]<cscore[i]){int t=cscore[i];cscore[i]=cscore[j];cscore[j]=t;t=cbuf[i];cbuf[i]=cbuf[j];cbuf[j]=t;}
  memcpy(&stCand[level*6],cbuf,nc*sizeof(int));stN[level]=nc;stIdx[level]=0;stFree[level]=free_;
  while(level>=0){
   nodes++;
   if(len>bestm){bestm=len;memcpy(best,path,sizeof(int)*len);saveBest(bestm);fprintf(stderr,"best %d (round %d nodes %ld)\n",bestm,nround,nodes);}
   if(stIdx[level]>=stN[level]){ // backtrack
     level--;
     if(level>=0){ len--; int w=path[len]; pos[w]=-1; /* restore free */ free_=stFree[level]; /* hmm */ }
     continue;
   }
   int w=stCand[level*6+stIdx[level]]; stIdx[level]++;
   int sc=freecnt(w);
   int nf=free_-sc;
   if(len+1+nf<=bestm) continue; // prune
   pos[w]=len; path[len]=w; len++;
   level++;
   stFree[level-1]=free_; // free before this move
   free_=nf;
   // candidates for new cur=w
   int nc2=0;
   for(int k=0;k<6;k++){int u=A(w,k);if(pos[u]>=0)continue;int vis=0;
     for(int j=0;j<6;j++)if(pos[A(u,j)]>=0)vis++;
     if(vis==1){cbuf[nc2]=u;cscore[nc2]=freecnt(u);nc2++;}}
   for(int i=0;i<nc2;i++)for(int j=i+1;j<nc2;j++)if(cscore[j]<cscore[i]){int t=cscore[i];cscore[i]=cscore[j];cscore[j]=t;t=cbuf[i];cbuf[i]=cbuf[j];cbuf[j]=t;}
   memcpy(&stCand[level*6],cbuf,nc2*sizeof(int));stN[level]=nc2;stIdx[level]=0;stFree[level]=free_;
   if(nc2==0 && len+free_<=bestm){ /* will backtrack next iter */ }
  }
 }
 printf("best %d rounds %d nodes %ld\n",bestm,nround,nodes);return 0;}
