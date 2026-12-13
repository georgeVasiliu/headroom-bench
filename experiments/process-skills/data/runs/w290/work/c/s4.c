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
static unsigned long long rs = 8812455463325252ULL;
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
    for(int k=0;k<6;k++){int u=adj[v][k]; if(inpath[u]>=0){int d=inpath[u]-i; if(d<0)d=-d; if(d==1)nn++; else {printf("CHORD %d %d\n",i,inpath[u]);return 0;}}}
    if((i==0||i==m-1)?(nn!=1):(nn!=2)){printf("DEG %d nn=%d\n",i,nn);return 0;}
  }
  for(int i=0;i<m;i++){ int v=path_[i]; int c=0; for(int k=0;k<6;k++) if(inpath[adj[v][k]]>=0)c++; if(c!=cnt[v]){printf("CNT %d\n",v);return 0;} }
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
// reshape: endpoint e, neighbor w with cnt==2, other S-neighbour at index j<=m-3
// new path = P[0..j], w, P[m-1],...,P[j+2]   (drops P[j+1])
static int tmp_[N];
static void shape_apply(int j,int w){
  int k=0;
  for(int i=0;i<=j;i++) tmp_[k++]=path_[i];
  tmp_[k++]=w;
  for(int i=m-1;i>=j+2;i--) tmp_[k++]=path_[i];
  int dropped=path_[j+1];
  memcpy(path_,tmp_,sizeof(int)*k); m=k;
  for(int i=0;i<m;i++) inpath[path_[i]]=i;
  inpath[dropped]=-1;
  for(int i=0;i<6;i++) cnt[adj[dropped][i]]--;
  for(int i=0;i<6;i++) cnt[adj[w][i]]++;
}
static int try_extend(int mode){
  int e=path_[m-1]; int c1[6],n1=0;
  for(int i=0;i<6;i++){int w=adj[e][i]; if(inpath[w]<0 && cnt[w]==1) c1[n1++]=w;}
  if(!n1) return 0;
  int pick;
  if(mode==0) pick=c1[rndi(n1)];
  else {int bv=100,bi=0;for(int i=0;i<n1;i++){int a=avail(c1[i]);if(a<bv||(a==bv&&(rnd()&1))){bv=a;bi=i;}}pick=c1[bi];}
  addv(pick); return 1;
}
static int try_shape(void){
  int e=path_[m-1]; int c2[6],n2=0,js[6];
  for(int i=0;i<6;i++){
    int w=adj[e][i];
    if(inpath[w]>=0||cnt[w]!=2) continue;
    int o=-1;
    for(int k=0;k<6;k++){int u=adj[w][k]; if(u!=e && inpath[u]>=0){o=u;break;}}
    if(o>=0 && inpath[o]<=m-3){c2[n2]=w;js[n2]=inpath[o];n2++;}
  }
  if(!n2) return 0;
  int t=rndi(n2);
  shape_apply(js[t],c2[t]);
  return 1;
}
static void grow(int lim,int mode){
  int sh=0;
  while(1){
    if(try_extend(mode)) continue;
    if(sh<lim && try_shape()){sh++;continue;}
    break;
  }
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
  int lim = argc>5?atoi(argv[5]):50;
  int dbg = argc>6?atoi(argv[6]):0;
  for(int r=0;r<restarts;r++){ reset(); addv(rndi(N)); grow(lim,mode); if(dbg&&!check()){printf("gfail %d\n",m);return 1;} savebest("best.txt"); }
  fprintf(stderr,"greedy best %d\n",bestm);
  for(long it=0; it<iters; it++){
    reset(); for(int i=0;i<bestm;i++) addv(bestp[i]);
    int cut = 1+rndi(30);
    if(cut>=m-1) cut=m/2;
    for(int i=0;i<cut;i++) remlast();
    grow(lim,mode);
    if(rnd()&1){reverseAll(); grow(lim,mode);}
    if(dbg&&!check()){printf("ifail %ld %d\n",it,m);return 1;}
    savebest("best.txt");
    if((it&131071)==0) fprintf(stderr,"it %ld best %d\n",it,bestm);
  }
  printf("BEST %d\n",bestm);
  return 0;
}
