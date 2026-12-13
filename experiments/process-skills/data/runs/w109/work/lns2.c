#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define BUF (2*N+16)

int nbr[N][6];
int pos[N],cnt[N];
int buf[BUF]; int h,t,L;
int bestPath[N]; int bestL=0;
int posB[N],cntB[N],bufB[BUF],hB,tB,LB;
int ext[N],bestExt[N],bestDepth;
long long nodes,nodelimit;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd64()%(unsigned long long)n);}
static double now_s(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static double T0,tlim;
const char*OUTF;
void writebest(const char*);

void build(){
  int dims[3]={NX,NY,NZ};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int c[3]={x,y,z}; int k=0;
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){
      int w[3]={c[0],c[1],c[2]}; w[d]=(w[d]+s+dims[d])%dims[d];
      nbr[v][k++]=(w[0]*NY+w[1])*NZ+w[2];
    }
  }
}
static inline void addv(int v){ if(t>=BUF-2){fprintf(stderr,"overflow\n");exit(1);} t++; buf[t]=v; pos[v]=t; L++;
  for(int j=0;j<6;j++)cnt[nbr[v][j]]++; }
static inline void remv(){ int v=buf[t]; pos[v]=-1; L--; for(int j=0;j<6;j++)cnt[nbr[v][j]]--; t--; }
static inline void reset(){ for(int i=0;i<N;i++){pos[i]=-1;cnt[i]=0;} h=N; t=N-1; L=0; }
void savebest(){ bestL=L; for(int i=0;i<L;i++)bestPath[i]=buf[h+i]; writebest(OUTF); }
void savestate(){ memcpy(posB,pos,sizeof(pos));memcpy(cntB,cnt,sizeof(cnt));memcpy(bufB,buf,sizeof(buf));hB=h;tB=t;LB=L; }
void loadstate(){ memcpy(pos,posB,sizeof(pos));memcpy(cnt,cntB,sizeof(cnt));memcpy(buf,bufB,sizeof(buf));h=hB;t=tB;L=LB; }

static inline void reverse_path(){
  int n=L;
  for(int i=0;i<n/2;i++){int a=buf[h+i],b=buf[t-i];buf[h+i]=b;buf[t-i]=a;}
  for(int i=0;i<n;i++) pos[buf[h+i]]=h+i;
}

int cand[6];
static inline int getcand(int u){
  int nc=0;
  for(int i=0;i<6;i++){int v=nbr[u][i]; if(pos[v]<0&&cnt[v]==1) cand[nc++]=v;}
  return nc;
}
/* greedy grow from tail; mode 1 warnsdorff */
void grow_tail(int mode){
  while(1){
    int u=buf[t]; int nc=getcand(u);
    if(!nc)break;
    int pick;
    if(mode==0) pick=cand[rndi(nc)];
    else{ int best=99,bc=0,ba[6];
      for(int i=0;i<nc;i++){int v=cand[i],c=0;for(int j=0;j<6;j++){int w=nbr[v][j];if(pos[w]<0&&cnt[w]==0)c++;}if(c<best){best=c;bc=0;ba[bc++]=v;}else if(c==best)ba[bc++]=v;}
      pick=ba[rndi(bc)]; }
    addv(pick);
  }
}

void dfs(int cur,int depth){
  nodes++;
  if(depth>bestDepth){bestDepth=depth;memcpy(bestExt,ext,sizeof(int)*depth);}
  if(nodes>nodelimit) return;
  int nc=getcand(cur);
  if(!nc) return;
  int key[6],cd[6];
  for(int i=0;i<nc;i++){cd[i]=cand[i];int v=cand[i],c=0;for(int j=0;j<6;j++){int w=nbr[v][j];if(pos[w]<0&&cnt[w]==0)c++;}key[i]=c;}
  for(int i=nc-1;i>0;i--){int j=rndi(i+1);int tv=cd[i];cd[i]=cd[j];cd[j]=tv;int tk=key[i];key[i]=key[j];key[j]=tk;}
  for(int i=1;i<nc;i++){int tv=cd[i],tk=key[i],j=i-1;while(j>=0&&key[j]>tk){cd[j+1]=cd[j];key[j+1]=key[j];j--;}cd[j+1]=tv;key[j+1]=tk;}
  for(int i=0;i<nc;i++){
    int v=cd[i];
    addv(v); ext[depth]=v;
    dfs(v,depth+1);
    remv();
    if(nodes>nodelimit) return;
  }
}

void writebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestL;i++){int v=bestPath[i];int z=v%NZ;int r=v/NZ;int y=r%NY;int x=r/NY;fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}

int main(int argc,char**argv){
  tlim=argc>1?atof(argv[1]):10.0;
  const char*outf=argc>2?argv[2]:"best.txt";
  rs=argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
  int NL=argc>4?atoi(argv[4]):20000;
  OUTF=outf; build(); T0=now_s();
  /* initial */
  reset(); addv(rndi(N));
  grow_tail(1);
  reverse_path(); grow_tail(1);
  savebest();
  int stall=0;
  while(now_s()-T0<tlim){
    if(stall>150){
      /* restart from best with perturbation */
      reset();
      int n=bestL;
      for(int i=0;i<n;i++) addv(bestPath[i]);
      int r=1+rndi(n/2>0?n/2:1);
      for(int i=0;i<r;i++) remv();
      bestDepth=0;nodes=0;nodelimit=NL*4;
      dfs(buf[t],0);
      for(int i=0;i<bestDepth;i++) addv(bestExt[i]);
      if(L>bestL) savebest();
      if(rndi(2)) reverse_path();
      stall=0;
      continue;
    }
    if(rndi(2)) reverse_path();
    savestate();
    int oldL=L;
    int maxr=L/2; if(maxr<1)maxr=1;
    int r=1+rndi(maxr);
    for(int i=0;i<r;i++) remv();
    bestDepth=0;nodes=0;nodelimit=NL;
    dfs(buf[t],0);
    for(int i=0;i<bestDepth;i++) addv(bestExt[i]);
    if(L>bestL){savebest();}
    if(L>=oldL){ stall=0; if(rndi(2)) reverse_path(); }
    else { loadstate(); stall++; if(rndi(3)==0) reverse_path(); }
  }
  writebest(outf);
  printf("best %d\n",bestL);
  return 0;
}
