#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int NX,NY,NZ,NV;
static int *adj; static int D=6;
#define A(v,k) adj[(v)*D+(k)]
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

int *pos; // index in path or -1
int *path, *best, *cur_p;

unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}

void build(){
  NV=NX*NY*NZ; adj=malloc(sizeof(int)*NV*6);
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), d=0;
    A(v,d++)=vid((x+1)%NX,y,z); A(v,d++)=vid((x+NX-1)%NX,y,z);
    A(v,d++)=vid(x,(y+1)%NY,z); A(v,d++)=vid(x,(y+NY-1)%NY,z);
    A(v,d++)=vid(x,y,(z+1)%NZ); A(v,d++)=vid(x,y,(z+NZ-1)%NZ);
  }
}
int cand[6];
static inline int freeAfter(int w){ // # of unvisited nb u of w with no visited nb other than w
  int c=0;
  for(int k=0;k<6;k++){int u=A(w,k); if(pos[u]>=0)continue; int vis=0;
    for(int j=0;j<6;j++) if(pos[A(u,j)]>=0) vis++;
    if(vis==0)c++; /* only w will be visited among its nb */ }
  return c;
}
// greedy extend from path[0..len-1], cur = path[len-1]
int extend(int len, int mode){
  int cur=path[len-1];
  while(1){
    int nc=0;
    for(int k=0;k<6;k++){int w=A(cur,k); if(pos[w]>=0)continue; int vis=0;
      for(int j=0;j<6;j++) if(pos[A(w,j)]>=0) vis++;
      if(vis==1) cand[nc++]=w;}
    if(nc==0)break;
    int pick;
    if(mode==0) pick=cand[rndi(nc)];
    else {
      int sc[6],bs=1000;
      for(int i=0;i<nc;i++){int w=cand[i],c=0;
        for(int k=0;k<6;k++){int u=A(w,k); if(pos[u]>=0)continue; int vis=0;
          for(int j=0;j<6;j++) if(pos[A(u,j)]>=0)vis++; if(vis==0)c++;}
        sc[i]=c; if(c<bs)bs=c;}
      int cnt=0; for(int i=0;i<nc;i++) if(sc[i]==bs)cnt++;
      int r=rndi(cnt); pick=-1;
      for(int i=0;i<nc;i++) if(sc[i]==bs){ if(r==0){pick=cand[i];break;} r--; }
    }
    pos[pick]=len; path[len++]=pick; cur=pick;
  }
  return len;
}
void saveBest(int len){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<len;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}
  fclose(f);
}
int main(int argc,char**argv){
  NX=argc>1?atoi(argv[1]):7; NY=argc>2?atoi(argv[2]):8; NZ=argc>3?atoi(argv[3]):9;
  long iters=argc>4?atol(argv[4]):1000000;
  rs = (argc>5?strtoull(argv[5],0,10):1)*2654435761ULL+1234567ULL; if(!rs)rs=1;
  int mode=argc>6?atoi(argv[6]):0;
  build();
  pos=malloc(sizeof(int)*NV); path=malloc(sizeof(int)*NV); best=malloc(sizeof(int)*NV);
  int *save=malloc(sizeof(int)*NV);
  for(int i=0;i<NV;i++)pos[i]=-1;
  int m=0;
  // initial: multi-start greedy
  for(int t=0;t<200;t++){
    for(int i=0;i<NV;i++)pos[i]=-1;
    int s=rndi(NV); path[0]=s; pos[s]=0; int L=extend(1,mode);
    if(L>m){m=L;memcpy(best,path,sizeof(int)*m);}
  }
  int bestm=m; memcpy(best,path,sizeof(int)*m);
  int curm=m;
  saveBest(bestm); fprintf(stderr,"init %d\n",bestm);
  for(long it=0;it<iters;it++){
    // truncate cur path at random point
    int cut = curm-1;
    int L = 1 + rndi(1+ (curm/2>0?curm/2:1)); // remove between 1 and curm/2+1
    cut = curm-1-L; if(cut<0)cut=0;
    for(int i=cut+1;i<curm;i++) pos[path[i]]=-1;
    curm=cut+1;
    int newm=extend(curm,mode);
    if(newm>bestm){bestm=newm;memcpy(best,path,sizeof(int)*bestm);saveBest(bestm);fprintf(stderr,"it %ld best %d\n",it,bestm);}
    // accept
    if(newm>=curm) { curm=newm; }
    else {
      // revert to best (copy best into path)
      for(int i=0;i<curm;i++)pos[path[i]]=-1;
      memcpy(path,best,sizeof(int)*bestm); for(int i=0;i<bestm;i++)pos[best[i]]=i; curm=bestm;
    }
    if((it&1023)==0){ // occasionally reverse
      if(rndi(2)){ for(int i=0;i<curm;i++)pos[path[i]]=-1;
        memcpy(path,best,sizeof(int)*bestm); for(int i=0;i<bestm;i++)pos[best[i]]=i; curm=bestm;}
    }
  }
  printf("best %d\n",bestm);
  return 0;
}
