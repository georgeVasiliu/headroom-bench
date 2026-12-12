#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504
static int adj[N][6];
static int inpath[N], path_[N], cnt[N];
static int m;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rndi(int n){ return (int)(rnd()% (unsigned long long)n);}
static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}

static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    int xx[6]={x,x,(x+1)%NX,(x+NX-1)%NX,x,x};
    int yy[6]={y,(y+1)%NY,y,y,y,(y+NY-1)%NY};
    int zz[6]={z,z,z,z,(z+1)%NZ,(z+NZ-1)%NZ};
    for(int i=0;i<6;i++) adj[v][k++]=idx(xx[i],yy[i],zz[i]);
  }
}
static void reset(void){ memset(inpath,-1,sizeof(inpath)); memset(cnt,0,sizeof(cnt)); m=0; }
static inline void addv(int w){
  path_[m++]=w; inpath[w]=m-1;
  for(int i=0;i<6;i++) cnt[adj[w][i]]++;
}
static inline void remlast(void){
  int w=path_[--m]; inpath[w]=-1;
  for(int i=0;i<6;i++) cnt[adj[w][i]]--;
}
static int cand[6];
static int avail(int w){
  int a=0;
  for(int i=0;i<6;i++){int u=adj[w][i]; if(inpath[u]<0 && cnt[u]==1) a++;}
  return a;
}
static void regrow(int mode){
  while(1){
    int e=path_[m-1],nc=0;
    for(int i=0;i<6;i++){int w=adj[e][i]; if(inpath[w]<0 && cnt[w]==1) cand[nc++]=w;}
    if(!nc) return;
    int pick;
    if(mode==0) pick=cand[rndi(nc)];
    else{
      int bv=100,bi=0;
      for(int i=0;i<nc;i++){int a=avail(cand[i]); if(a<bv||(a==bv&&(rnd()&1))){bv=a;bi=i;}}
      pick=cand[bi];
    }
    addv(pick);
  }
}
static int bestp[N],bestm=0;
static void savebest(void){
  if(m>bestm){ bestm=m; memcpy(bestp,path_,sizeof(int)*m);
    FILE*f=fopen("best.txt","w");
    for(int i=0;i<m;i++){int v=bestp[i];int z=v%NZ;int y=(v/NZ)%NY;int x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
  }
}
int main(int argc,char**argv){
  build();
  rs ^= (unsigned long long)(argc>1?atoi(argv[1]):12345)*2654435761ULL+1234567ULL;
  int mode = argc>2?atoi(argv[2]):1;
  long iters = argc>3?atol(argv[3]):1000000;
  // greedy restarts
  int restarts = 2000;
  for(int r=0;r<restarts;r++){
    reset(); addv(rndi(N)); regrow(mode); savebest();
  }
  fprintf(stderr,"greedy best %d\n",bestm);
  // ILS
  for(long it=0; it<iters; it++){
    // load best
    reset(); for(int i=0;i<bestm;i++) addv(bestp[i]);
    int cut = 1+rndi(25);
    if(cut>=m-1) cut=m/2;
    int side = rnd()&1;
    if(side){ // reverse
      for(int i=0;i<m/2;i++){int t=path_[i];path_[i]=path_[m-1-i];path_[m-1-i]=t;}
      for(int i=0;i<m;i++) inpath[path_[i]]=i;
    }
    for(int i=0;i<cut;i++) remlast();
    regrow(mode);
    savebest();
    if((it&1023)==0) fprintf(stderr,"it %ld best %d\n",it,bestm);
  }
  printf("BEST %d\n",bestm);
  return 0;
}
