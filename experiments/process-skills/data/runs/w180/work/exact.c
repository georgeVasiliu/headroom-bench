#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* generic torus grid: dims dx,dy,dz (size 1 => dimension absent) */
static int DX,DY,DZ,N,DEG;
static int nb[600][6];
static signed char inpath[600], cnt[600];
static int zc;
static int P[1200]; static int lo,hi;
static int best=0, bestP[600];
static long long nodes=0, nodeLimit=0;
static double timelimit=10.0; static clock_t t0;
static int stop=0;

static int vidx(int x,int y,int z){return (x*DY+y)*DZ+z;}

static inline void addv(int v,int front){
  if(cnt[v]==0) zc--;
  inpath[v]=1;
  for(int j=0;j<DEG;j++){int w=nb[v][j]; if(!inpath[w]&&cnt[w]==0) zc--; cnt[w]++;}
  if(front) P[--lo]=v; else P[hi++]=v;
}
static inline void remb(void){int v=P[hi-1]; inpath[v]=0; for(int j=0;j<DEG;j++){int w=nb[v][j]; cnt[w]--; if(!inpath[w]&&cnt[w]==0) zc++;} if(cnt[v]==0) zc++; hi--;}
static inline void remf(void){int v=P[lo]; inpath[v]=0; for(int j=0;j<DEG;j++){int w=nb[v][j]; cnt[w]--; if(!inpath[w]&&cnt[w]==0) zc++;} if(cnt[v]==0) zc++; lo++;}

static void dfs(void){
  int len=hi-lo;
  if(len>best){ best=len; memcpy(bestP,P+lo,len*sizeof(int)); }
  nodes++;
  if((nodes&0xFFFFF)==0){ if(((double)(clock()-t0))/CLOCKS_PER_SEC>timelimit){stop=1;} }
  if(stop) return;
  if(nodes>nodeLimit) return;
  int cv[12]; signed char cf[12]; int nc=0;
  int u=P[lo];
  for(int i=0;i<DEG;i++){int v=nb[u][i]; if(!inpath[v]&&cnt[v]==1){cv[nc]=v;cf[nc]=1;nc++;}}
  u=P[hi-1];
  for(int i=0;i<DEG;i++){int v=nb[u][i]; if(!inpath[v]&&cnt[v]==1){cv[nc]=v;cf[nc]=0;nc++;}}
  if(nc==0) return;
  if(len+nc+zc<=best) return;   /* valid upper bound */
  /* order by onward count */
  int key[12],ord[12];
  for(int i=0;i<nc;i++){int v=cv[i],o=0; for(int j=0;j<DEG;j++){int w=nb[v][j]; if(!inpath[w]&&cnt[w]==0)o++;} key[i]=o*4+(int)(rand()&3); ord[i]=i;}
  for(int i=1;i<nc;i++){int t=ord[i],j=i-1; while(j>=0&&key[ord[j]]>key[t]){ord[j+1]=ord[j];j--;} ord[j+1]=t;}
  for(int i=0;i<nc;i++){
    int id=ord[i];
    if(cf[id]){addv(cv[id],1);dfs();remf();} else {addv(cv[id],0);dfs();remb();}
    if(stop||nodes>nodeLimit) return;
  }
}

int main(int argc,char**argv){
  DX=atoi(argv[1]);DY=atoi(argv[2]);DZ=argc>3?atoi(argv[3]):1;
  timelimit=argc>4?atof(argv[4]):10.0;
  nodeLimit=argc>5?atoll(argv[5]):100000000000LL;
  N=DX*DY*DZ;
  srand(argc>6?atoi(argv[6]):1);
  DEG=0;
  int dxs[3]={DX,DY,DZ};
  int has[3]; for(int k=0;k<3;k++) has[k]=dxs[k]>1;
  for(int x=0;x<DX;x++)for(int y=0;y<DY;y++)for(int z=0;z<DZ;z++){
    int v=vidx(x,y,z); int k=0;
    int c[3]={x,y,z};
    for(int d=0;d<3;d++) if(has[d]){
      int cc[3]={x,y,z};
      cc[d]=(c[d]+1)%dxs[d]; k++, nb[v][k-1]=vidx(cc[0],cc[1],cc[2]);
      cc[d]=(c[d]+dxs[d]-1)%dxs[d]; nb[v][k++]=vidx(cc[0],cc[1],cc[2]);
    }
    if(k>DEG)DEG=k;
  }
  t0=clock();
  memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt)); zc=N; lo=hi=600;
  addv(0,0);
  dfs();
  fprintf(stderr,"dims %dx%dx%d N=%d best=%d nodes=%lld t=%.2f stop=%d\n",DX,DY,DZ,N,best,nodes,((double)(clock()-t0))/CLOCKS_PER_SEC,stop);
  FILE*f=fopen("d2.txt","w");
  for(int i=0;i<best;i++){int v=bestP[i]; int z=v%DZ,y=(v/DZ)%DY,x=v/(DZ*DY); fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
  printf("%d\n",best);
  return 0;
}
