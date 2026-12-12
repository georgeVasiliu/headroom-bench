#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

int nbr[N][6];
int pos[N];
int cnt[N];
int st[N];
int bestPath[N]; int bestL=0;
int nodes=0, limit=0;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd64()%(unsigned long long)n);}
static double now_s(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

void build(){
  int dims[3]={NX,NY,NZ};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z;
    int c[3]={x,y,z}; int k=0;
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){
      int w[3]={c[0],c[1],c[2]};
      w[d]=(w[d]+s+dims[d])%dims[d];
      nbr[v][k++]=(w[0]*NY+w[1])*NZ+w[2];
    }
  }
}
static inline void addv(int v){pos[v]=1;for(int j=0;j<6;j++)cnt[nbr[v][j]]++;}
static inline void remv(int v){pos[v]=-1;for(int j=0;j<6;j++)cnt[nbr[v][j]]--;}

void savebest(int d){bestL=d;for(int i=0;i<d;i++)bestPath[i]=st[i];}

/* DFS; returns nothing, uses globals. mode: 1=warnsdorff */
void dfs(int d){
  nodes++;
  if(nodes>limit) return;
  if(d>bestL){ savebest(d); }
  int u=st[d-1];
  int cand[6],nc=0;
  for(int i=0;i<6;i++){int v=nbr[u][i]; if(pos[v]<0 && cnt[v]==1) cand[nc++]=v;}
  if(!nc) return;
  /* order by onward count ascending */
  int key[6];
  for(int i=0;i<nc;i++){
    int v=cand[i],c=0;
    for(int j=0;j<6;j++){int w=nbr[v][j]; if(pos[w]<0&&cnt[w]==0)c++;}
    key[i]=c;
  }
  /* insertion sort with random tie-break: shuffle first */
  for(int i=nc-1;i>0;i--){int j=rndi(i+1);int tv=cand[i];cand[i]=cand[j];cand[j]=tv;int tk=key[i];key[i]=key[j];key[j]=tk;}
  for(int i=1;i<nc;i++){int tv=cand[i],tk=key[i],j=i-1;while(j>=0&&key[j]>tk){cand[j+1]=cand[j];key[j+1]=key[j];j--;}cand[j+1]=tv;key[j+1]=tk;}
  for(int i=0;i<nc;i++){
    int v=cand[i];
    addv(v); st[d]=v;
    dfs(d+1);
    remv(v);
    if(nodes>limit) return;
  }
}

void writebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestL;i++){
    int v=bestPath[i]; int z=v%NZ; int r=v/NZ; int y=r%NY; int x=r/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10.0;
  const char*outf=argc>2?argv[2]:"best.txt";
  rs=argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
  int lim = argc>4?atoi(argv[4]):200000;
  build();
  double t0=now_s();
  for(int i=0;i<N;i++){pos[i]=-1;cnt[i]=0;}
  while(now_s()-t0<tlim){
    for(int i=0;i<N;i++){pos[i]=-1;cnt[i]=0;}
    int s=rndi(N);
    st[0]=s; addv(s);
    nodes=0; limit=lim;
    dfs(1);
    if(bestL>0){ /* nothing */ }
  }
  writebest(outf);
  printf("best %d\n",bestL);
  return 0;
}
