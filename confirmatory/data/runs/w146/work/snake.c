#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

int nbr[N][6];
int inS[N];
int cnt[N];
int addable;
int path[N];
int bestlen=0, bestpath[N];
long long nodes=0, nodeLimit=0;
int WA=0, WB=1;
int useBound=1;
int K=20;
long long rb2=2000;

static uint64_t rs=0x9E3779B97F4A7C15ULL;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(uint64_t)n); }

void buildNbr(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int i=(x*NY+y)*NZ+z; int k=0;
    int d[3]={NX,NY,NZ};
    for(int a=0;a<3;a++)for(int s=-1;s<=1;s+=2){
      int t[3]={x,y,z}; t[a]=(t[a]+s+d[a])%d[a];
      nbr[i][k++]=(t[0]*NY+t[1])*NZ+t[2];
    }
  }
}

static inline void addv(int v){
  if(cnt[v]<=1) addable--;
  inS[v]=1;
  for(int k=0;k<6;k++){ int w=nbr[v][k]; if(!inS[w] && ++cnt[w]==2) addable--; }
}
static inline void remv(int v){
  inS[v]=0;
  for(int k=0;k<6;k++){ int w=nbr[v][k]; if(!inS[w] && --cnt[w]==1) addable++; }
  if(cnt[v]<=1) addable++;
}

void dfs(int depth){
  if(depth>bestlen){ bestlen=depth; memcpy(bestpath,path,sizeof(int)*depth); }
  if(useBound && depth+addable<=bestlen) return;
  if(nodes>=nodeLimit) return;
  int u=path[depth-1];
  int cand[6],score[6],nc=0;
  for(int k=0;k<6;k++){
    int v=nbr[u][k];
    if(inS[v]||cnt[v]!=1) continue;
    int dmg=0, fr=0;
    for(int m=0;m<6;m++){ int w=nbr[v][m]; if(!inS[w]){ if(cnt[w]>=1) dmg++; else fr++; } }
    cand[nc]=v; score[nc]=WA*dmg+WB*fr; nc++;
  }
  if(nc==0) return;
  for(int i=nc-1;i>0;i--){ int j=rndi(i+1);
    int t=cand[i];cand[i]=cand[j];cand[j]=t; t=score[i];score[i]=score[j];score[j]=t; }
  for(int i=1;i<nc;i++){ int c=cand[i],s=score[i],j=i-1;
    while(j>=0&&score[j]>s){cand[j+1]=cand[j];score[j+1]=score[j];j--;} cand[j+1]=c;score[j+1]=s; }
  for(int i=0;i<nc;i++){
    int v=cand[i];
    nodes++;
    path[depth]=v; addv(v);
    dfs(depth+1);
    remv(v);
    if(nodes>=nodeLimit) return;
  }
}

void reset(){
  memset(inS,0,sizeof(inS)); memset(cnt,0,sizeof(cnt)); addable=N;
}

void rebuild(int d){
  memset(inS,0,sizeof(inS)); memset(cnt,0,sizeof(cnt));
  for(int i=0;i<d;i++) inS[path[i]]=1;
  for(int i=0;i<d;i++) for(int k=0;k<6;k++) cnt[nbr[path[i]][k]]++;
  addable=0;
  for(int v=0;v<N;v++) if(!inS[v]&&cnt[v]<=1) addable++;
}

int main(int argc,char**argv){
  long long budget = argc>1?atoll(argv[1]):1000000;
  int rb = argc>2?atoi(argv[2]):1000;
  if(argc>3) WA=atoi(argv[3]);
  if(argc>4) WB=atoi(argv[4]);
  if(argc>5) useBound=atoi(argv[5]);
  if(argc>6) rs=strtoull(argv[6],0,10)*2654435761ULL+12345;
  const char*outf = argc>7?argv[7]:"best.txt";
  if(argc>8) K=atoi(argv[8]);
  if(argc>9) rb2=atoll(argv[9]);
  long long phaseA = budget/2;
  buildNbr();
  /* Phase A: random restarts */
  while(nodes<phaseA){
    reset();
    int start=rndi(N);
    path[0]=start; addv(start);
    nodeLimit=nodes+rb;
    dfs(1);
    remv(start);
  }
  /* Phase B: ILS */
  int tmp[N];
  while(nodes<budget){
    int L=bestlen;
    int k=1+rndi(K);
    int d=L-k;
    if(d<1) { d=1; }
    memcpy(tmp,bestpath,sizeof(int)*L);
    int rev=rndi(2);
    for(int i=0;i<d;i++) path[i]= rev? tmp[L-1-i] : tmp[i];
    rebuild(d);
    nodeLimit=nodes+rb2;
    dfs(d);
  }
  printf("best %d  nodes %lld\n",bestlen,nodes);
  FILE*f=fopen(outf,"w");
  for(int i=0;i<bestlen;i++){
    int v=bestpath[i];
    int x=v/(NY*NZ), r=v%(NY*NZ), y=r/NZ, z=r%NZ;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
  return 0;
}
