#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
int adj[N][6];
static int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline unsigned rr(unsigned n){return (unsigned)(xr()%n);}
void build(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    adj[v][k++]=idx((x+1)%NX,y,z); adj[v][k++]=idx((x+NX-1)%NX,y,z);
    adj[v][k++]=idx(x,(y+1)%NY,z); adj[v][k++]=idx(x,(y+NY-1)%NY,z);
    adj[v][k++]=idx(x,y,(z+1)%NZ); adj[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}
int onpath[N],blocked[N],cnt0;
int pathbuf[N+4], *path=pathbuf+2;
int lo,hi;
int bestlen=0; short bestbuf[N];
long long nodes=0, nodebudget=0;
double t0;
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
static inline void addv(int v){onpath[v]=1;for(int i=0;i<6;i++){int w=adj[v][i]; if(!onpath[w]&&blocked[w]==0)cnt0--; blocked[w]++;}}
static inline void remv(int v){onpath[v]=0;for(int i=0;i<6;i++){int w=adj[v][i]; blocked[w]--; if(!onpath[w]&&blocked[w]==0)cnt0++;}}
static void save(int len){
  bestlen=len; memcpy(bestbuf,path+lo,len*sizeof(int));
  printf("len %d nodes %lld t %.2f\n",len,nodes,now()-t0);fflush(stdout);
  FILE*f=fopen("best_dfs2.txt","w");
  for(int i=0;i<bestlen;i++){int v=bestbuf[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}
typedef struct{int v;int sc;} C;
int cmpC(const void*a,const void*b){const C*x=a,*y=b;return y->sc-x->sc;}
void dfs(){
  nodes++;
  int len=hi-lo+1;
  if(len>bestlen) save(len);
  if(nodes>nodebudget) return;
  if(len+cnt0+1<=bestlen) return;
  C cf[12]; int nf=0;
  for(int e=0;e<2;e++){
    int ev = e? path[hi] : path[lo];
    for(int i=0;i<6;i++){int w=adj[ev][i]; if(!onpath[w]&&blocked[w]==1){
      /* score = cnt0 after adding w */
      int t=0; for(int q=0;q<6;q++){int u=adj[w][q]; if(!onpath[u]&&blocked[u]==0)t++;}
      cf[nf].v=w; cf[nf].sc=(cnt0-t)*8 - e*4 + (int)rr(4); nf++;
    }}
  }
  if(nf==0) return;
  qsort(cf,nf,sizeof(C),cmpC);
  for(int i=0;i<nf;i++){
    int v=cf[i].v;
    int front = (cf[i].sc%8<4)?0:1; /* not reliable; recompute below */
    /* determine end by adjacency */
    int isf = 0;
    for(int q=0;q<6;q++) if(adj[path[lo]][q]==v) {isf=1;break;}
    if(isf){lo--;path[lo]=v;addv(v);dfs();remv(v);lo++;}
    else {hi++;path[hi]=v;addv(v);dfs();remv(v);hi--;}
    if(nodes>nodebudget) return;
    if(len+cnt0+1<=bestlen) return;
  }
}
int main(int argc,char**argv){
  build();
  int restarts=argc>1?atoi(argv[1]):10;
  long long per=argc>2?atoll(argv[2]):50000000LL;
  if(argc>3) rs=atoll(argv[3])*2654435761ULL+12345;
  t0=now();
  for(int r=0;r<restarts;r++){
    memset(onpath,0,sizeof onpath);memset(blocked,0,sizeof blocked);cnt0=N;
    lo=hi=N/2+2; int s=(int)rr(N); path[lo]=s; onpath[s]=1; cnt0--; for(int i=0;i<6;i++){int w=adj[s][i]; if(blocked[w]==0)cnt0--; blocked[w]++;}
    long long st=nodes; nodebudget=nodes+per;
    dfs();
    printf("restart %d best %d nodes %lld t %.2f\n",r,bestlen,nodes-st,now()-t0);fflush(stdout);
    if(now()-t0>1e9) break;
  }
  printf("BEST %d t %.2f\n",bestlen,now()-t0);
  return 0;
}
