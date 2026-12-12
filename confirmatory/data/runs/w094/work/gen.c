#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int ndim, dims[4], NV, DEG;
static int *adj, *pos, *path, *best, *tmp;
static int *strides;
static inline int vid(const int*c){int v=0;for(int i=0;i<ndim;i++)v+=c[i]*strides[i];return v;}
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
void build(){
  NV=1;for(int i=0;i<ndim;i++)NV*=dims[i];
  strides=malloc(sizeof(int)*ndim);strides[ndim-1]=1;
  for(int i=ndim-2;i>=0;i--)strides[i]=strides[i+1]*dims[i+1];
  DEG=2*ndim; adj=malloc(sizeof(int)*NV*DEG);
  int c[4],w[4];
  for(int v=0;v<NV;v++){int t=v;for(int i=ndim-1;i>=0;i--){c[i]=t%dims[i];t/=dims[i];}
    int d=0;
    for(int i=0;i<ndim;i++)for(int s=0;s<2;s++){
      for(int j=0;j<ndim;j++)w[j]=c[j];
      w[i]=(c[i]+(s?1:dims[i]-1))%dims[i];
      adj[v*DEG+d++]=vid(w);}
  }
}
int cand[8],sc[8];
static inline int freecnt(int w){int c=0;
  for(int k=0;k<DEG;k++){int u=adj[w*DEG+k];if(pos[u]>=0)continue;int vis=0;
    for(int j=0;j<DEG;j++)if(pos[adj[u*DEG+j]]>=0)vis++;
    if(vis==0)c++;}
  return c;}
int extend(int len,int rp){
  int cur=path[len-1];
  while(1){int nc=0;
    for(int k=0;k<DEG;k++){int w=adj[cur*DEG+k];if(pos[w]>=0)continue;int vis=0;
      for(int j=0;j<DEG;j++)if(pos[adj[w*DEG+j]]>=0)vis++;
      if(vis==1)cand[nc++]=w;}
    if(nc==0)break;
    int pick;
    if(nc==1)pick=cand[0];
    else if(rp&&rndi(100)<rp)pick=cand[rndi(nc)];
    else{int bs=1<<30;for(int i=0;i<nc;i++){sc[i]=freecnt(cand[i]);if(sc[i]<bs)bs=sc[i];}
      int cnt=0;for(int i=0;i<nc;i++)if(sc[i]==bs)cnt++;int r=rndi(cnt);pick=-1;
      for(int i=0;i<nc;i++)if(sc[i]==bs){if(r==0){pick=cand[i];break;}r--;}}
    pos[pick]=len;path[len++]=pick;cur=pick;}
  return len;}
void saveBest(int len,const char*fn){FILE*f=fopen(fn,"w");int c[4];
  for(int i=0;i<len;i++){int v=best[i];for(int j=ndim-1;j>=0;j--){c[j]=v%dims[j];v/=dims[j];}
    for(int j=0;j<ndim;j++)fprintf(f,"%d ",c[j]);fprintf(f,"\n");}fclose(f);}
int main(int argc,char**argv){
  ndim=atoi(argv[1]);for(int i=0;i<ndim;i++)dims[i]=atoi(argv[2+i]);
  double tlim=atof(argv[2+ndim]); rs=strtoull(argv[3+ndim],0,10)*2654435761ULL+1234567ULL;if(!rs)rs=1;
  int T=atoi(argv[4+ndim]); int rp=atoi(argv[5+ndim]);
  build();pos=malloc(sizeof(int)*NV);path=malloc(sizeof(int)*NV);
  best=malloc(sizeof(int)*NV);tmp=malloc(sizeof(int)*NV);
  for(int i=0;i<NV;i++)pos[i]=-1;
  int bestm=0;clock_t t0=clock();
  while((double)(clock()-t0)/CLOCKS_PER_SEC<0.05*tlim){
    for(int i=0;i<NV;i++)pos[i]=-1;
    int s=rndi(NV);path[0]=s;pos[s]=0;int L=extend(1,rp);
    if(L>bestm){bestm=L;memcpy(best,path,sizeof(int)*L);}}
  saveBest(bestm,"best.txt");fprintf(stderr,"init %d\n",bestm);
  int curm=bestm;memcpy(path,best,sizeof(int)*bestm);
  long it=0,fail=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){it++;
    int maxrem=curm-1;if(maxrem<1)maxrem=1;int rem=1+rndi(maxrem);
    int cut=curm-1-rem;if(cut<0)cut=0;int base=cut+1;int bestL=-1;
    for(int t=0;t<T;t++){
      for(int i=base;i<curm;i++)pos[path[i]]=-1;
      int L=extend(base,rp);
      if(L>bestL){bestL=L;memcpy(tmp,path,sizeof(int)*L);}
      for(int i=base;i<L;i++)pos[tmp[i]]=-1;}
    if(bestL>bestm){bestm=bestL;memcpy(best,tmp,sizeof(int)*bestm);saveBest(bestm,"best.txt");fprintf(stderr,"it %ld best %d\n",it,bestm);}
    if(bestL>=curm){curm=bestL;memcpy(path,tmp,sizeof(int)*curm);
      for(int i=0;i<curm;i++)pos[path[i]]=i;fail=0;}
    else{fail++;
      for(int i=0;i<curm;i++)pos[path[i]]=-1;
      curm=bestm;memcpy(path,best,sizeof(int)*curm);
      for(int i=0;i<curm;i++)pos[path[i]]=i;}
    if(fail>3000){for(int i=0;i<curm;i++)pos[path[i]]=-1;
      int s=rndi(NV);path[0]=s;pos[s]=0;curm=extend(1,rp);fail=0;
      if(curm>bestm){bestm=curm;memcpy(best,path,sizeof(int)*curm);saveBest(bestm,"best.txt");fprintf(stderr,"rs best %d\n",bestm);}}}
  printf("best %d iters %ld\n",bestm,it);return 0;}
