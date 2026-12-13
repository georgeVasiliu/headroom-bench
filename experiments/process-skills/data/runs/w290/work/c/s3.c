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
    int xx[6]={(x+1)%NX,(x+NX-1)%NX,x,x,x,x};
    int yy[6]={y,y,(y+1)%NY,(y+NY-1)%NY,y,y};
    int zz[6]={z,z,z,z,(z+1)%NZ,(z+NZ-1)%NZ};
    for(int i=0;i<6;i++) adj[v][k++]=idx(xx[i],yy[i],zz[i]);
  }
}
static int check(void){
  for(int i=0;i<m;i++){
    int v=path_[i], nn=0;
    for(int k=0;k<6;k++){int u=adj[v][k]; if(inpath[u]>=0){int d=inpath[u]-i; if(d<0)d=-d; if(d==1)nn++; else {printf("CHORD at %d %d\n",i,inpath[u]);return 0;}}}
    if((i==0||i==m-1)?(nn!=1):(nn!=2)){printf("DEG %d nn=%d\n",i,nn);return 0;}
  }
  for(int i=0;i<m;i++){ int v=path_[i]; int c=0; for(int k=0;k<6;k++) if(inpath[adj[v][k]]>=0)c++; if(c!=cnt[v]){printf("CNT mismatch %d\n",v);return 0;} }
  return 1;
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
static void reverseAll(void){
  for(int i=0;i<m/2;i++){int t=path_[i];path_[i]=path_[m-1-i];path_[m-1-i]=t;}
  for(int i=0;i<m;i++) inpath[path_[i]]=i;
}
static int avail(int w){
  int a=0;
  for(int i=0;i<6;i++){int u=adj[w][i]; if(inpath[u]<0 && cnt[u]==1) a++;}
  return a;
}
static void insert_rev(int j,int w){
  int lo=j+1,hi=m-1;
  while(lo<hi){int t=path_[lo];path_[lo]=path_[hi];path_[hi]=t;lo++;hi--;}
  memmove(&path_[j+2],&path_[j+1],sizeof(int)*(m-(j+1)));
  path_[j+1]=w; m++;
  for(int i=j+1;i<m;i++) inpath[path_[i]]=i;
  for(int i=0;i<6;i++) cnt[adj[w][i]]++;
}
static int step(int mode){
  int e=path_[m-1];
  int c1[6],n1=0,c2[6],n2=0;
  for(int i=0;i<6;i++){
    int w=adj[e][i];
    if(inpath[w]>=0) continue;
    if(cnt[w]==1) c1[n1++]=w;
    else if(cnt[w]==2 && m>=4){
      int o=-1;
      for(int k=0;k<6;k++){int u=adj[w][k]; if(u!=e && inpath[u]>=0){o=u;break;}}
      if(o>=0 && inpath[o]<=m-3) c2[n2++]=w;
    }
  }
  if(n1){
    int pick;
    if(mode==0) pick=c1[rndi(n1)];
    else{int bv=100,bi=0;for(int i=0;i<n1;i++){int a=avail(c1[i]);if(a<bv||(a==bv&&(rnd()&1))){bv=a;bi=i;}}pick=c1[bi];}
    addv(pick); return 1;
  }
  if(n2){
    int w=c2[rndi(n2)];
    int o=-1;
    for(int k=0;k<6;k++){int u=adj[w][k]; if(u!=e && inpath[u]>=0){o=u;break;}}
    insert_rev(inpath[o],w); return 1;
  }
  return 0;
}
static int bestp[N],bestm=0;
static void savebest(const char*fn){
  if(m>bestm){ bestm=m; memcpy(bestp,path_,sizeof(int)*m);
    FILE*f=fopen(fn,"w");
    for(int i=0;i<m;i++){int v=bestp[i];int z=v%NZ;int y=(v/NZ)%NY;int x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
  }
}
int main(int argc,char**argv){
  build();
  rs ^= (unsigned long long)(argc>1?atoi(argv[1]):12345)*2654435761ULL+1234567ULL;
  int mode = argc>2?atoi(argv[2]):0;
  long iters = argc>3?atol(argv[3]):1000000;
  int restarts = argc>4?atoi(argv[4]):2000;
  int dbg = argc>5?atoi(argv[5]):0;
  for(int r=0;r<restarts;r++){ reset(); addv(rndi(N)); while(step(mode)) if(dbg&&!check()){printf("greedy fail r=%d m=%d\n",r,m);return 1;} savebest("best.txt"); }
  fprintf(stderr,"greedy best %d\n",bestm);
  for(long it=0; it<iters; it++){
    reset(); for(int i=0;i<bestm;i++) addv(bestp[i]);
    if(rnd()&1) reverseAll();
    int cut = 1+rndi(25);
    if(cut>=m-1) cut=m/2;
    for(int i=0;i<cut;i++) remlast();
    while(step(mode)) if(dbg&&!check()){printf("ils fail it=%ld m=%d\n",it,m);return 1;}
    savebest("best.txt");
    if((it&65535)==0) fprintf(stderr,"it %ld best %d\n",it,bestm);
  }
  printf("BEST %d\n",bestm);
  return 0;
}
