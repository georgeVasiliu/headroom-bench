#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

int nbr[N][7]; int dg[N];
int allow[N];
int pos[N],cnt[N],st[N],bestPath[N]; int bestL=0;
long long nodes,limit;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd64()%(unsigned long long)n);}
static double now_s(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static double T0;

void build(){
  int dims[3]={NX,NY,NZ};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int c[3]={x,y,z}; int k=0;
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){
      int w[3]={c[0],c[1],c[2]}; w[d]=(w[d]+s+dims[d])%dims[d];
      int u=(w[0]*NY+w[1])*NZ+w[2];
      if(allow[u]&&allow[v]) nbr[v][k++]=u;
    }
    dg[v]=k;
  }
}
static inline void addv(int v){pos[v]=1;for(int j=0;j<dg[v];j++)cnt[nbr[v][j]]++;}
static inline void remv(int v){pos[v]=-1;for(int j=0;j<dg[v];j++)cnt[nbr[v][j]]--;}
void savebest(int d){bestL=d;for(int i=0;i<d;i++)bestPath[i]=st[i];}

void dfs(int d){
  if(++nodes>limit)return;
  if(d>bestL)savebest(d);
  int u=st[d-1]; int cand[6],key[6],nc=0;
  for(int i=0;i<dg[u];i++){int v=nbr[u][i]; if(pos[v]<0&&cnt[v]==1)cand[nc++]=v;}
  if(!nc)return;
  for(int i=0;i<nc;i++){int v=cand[i],c=0;for(int j=0;j<dg[v];j++){int w=nbr[v][j];if(pos[w]<0&&cnt[w]==0)c++;}key[i]=c;}
  for(int i=nc-1;i>0;i--){int j=rndi(i+1);int tv=cand[i];cand[i]=cand[j];cand[j]=tv;int tk=key[i];key[i]=key[j];key[j]=tk;}
  for(int i=1;i<nc;i++){int tv=cand[i],tk=key[i],j=i-1;while(j>=0&&key[j]>tk){cand[j+1]=cand[j];key[j+1]=key[j];j--;}cand[j+1]=tv;key[j+1]=tk;}
  for(int i=0;i<nc;i++){int v=cand[i];addv(v);st[d]=v;dfs(d+1);remv(v);if(nodes>limit)return;}
}

int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10.0;
  const char*outf=argc>2?argv[2]:"best.txt";
  rs=argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
  limit=argc>4?atoll(argv[4]):1000000;
  int mode=argc>5?atoi(argv[5]):1;
  int p=argc>6?atoi(argv[6]):3;
  int res=argc>7?atoi(argv[7]):0;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z;
    allow[v] = (mode==0) ? 1 : (((x+y+z)%p+p)%p != res);
  }
  build();
  int nallow=0; for(int i=0;i<N;i++) nallow+=allow[i];
  T0=now_s();
  while(now_s()-T0<tlim){
    for(int i=0;i<N;i++){pos[i]=-1;cnt[i]=0;}
    int s; do{s=rndi(N);}while(!allow[s]);
    st[0]=s; addv(s); nodes=0; dfs(1);
  }
  FILE*f=fopen(outf,"w");
  for(int i=0;i<bestL;i++){int v=bestPath[i];int z=v%NZ;int r=v/NZ;int y=r%NY;int x=r/NY;fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
  printf("FINAL best %d / allowed %d\n",bestL,nallow);
  return 0;
}
