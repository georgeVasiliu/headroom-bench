#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

int nbr[N][6];
int inS[N], cnt[N], addable;
int path[N];
int bestlen=0, bestpath[N];
long long nodes=0, nodeLimit=0;
int WA=0, WB=1;
static uint64_t rs=99;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(uint64_t)n); }

void buildNbr(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int i=(x*NY+y)*NZ+z; int k=0; int d[3]={NX,NY,NZ};
    for(int a=0;a<3;a++)for(int s=-1;s<=1;s+=2){
      int t[3]={x,y,z}; t[a]=(t[a]+s+d[a])%d[a];
      nbr[i][k++]=(t[0]*NY+t[1])*NZ+t[2];
    }
  }
}
static inline void addv(int v){ if(cnt[v]<=1) addable--; inS[v]=1;
  for(int k=0;k<6;k++){ int w=nbr[v][k]; if(!inS[w] && ++cnt[w]==2) addable--; } }
static inline void remv(int v){ inS[v]=0;
  for(int k=0;k<6;k++){ int w=nbr[v][k]; if(!inS[w] && --cnt[w]==1) addable++; }
  if(cnt[v]<=1) addable++; }

void dfs(int depth){
  if(depth>bestlen){ bestlen=depth; memcpy(bestpath,path,sizeof(int)*depth); }
  if(depth+addable<=bestlen) return;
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
  for(int i=nc-1;i>0;i--){ int j=rndi(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t; t=score[i];score[i]=score[j];score[j]=t; }
  for(int i=1;i<nc;i++){ int c=cand[i],s=score[i],j=i-1;
    while(j>=0&&score[j]>s){cand[j+1]=cand[j];score[j+1]=score[j];j--;} cand[j+1]=c;score[j+1]=s; }
  for(int i=0;i<nc;i++){
    int v=cand[i]; nodes++;
    path[depth]=v; addv(v); dfs(depth+1); remv(v);
    if(nodes>=nodeLimit) return;
  }
}

int main(int argc,char**argv){
  long long budget = argc>1?atoll(argv[1]):1000000;
  if(argc>2) WA=atoi(argv[2]);
  if(argc>3) WB=atoi(argv[3]);
  if(argc>4) rs=strtoull(argv[4],0,10)*2654435761ULL+12345;
  const char*inf=argc>5?argv[5]:"";
  const char*outf=argc>6?argv[6]:"bnb.txt";
  int startV=argc>7?atoi(argv[7]):-1;
  int fullSearch = argc>8?atoi(argv[8]):0;
  buildNbr();
  if(inf[0]){
    FILE*f=fopen(inf,"r"); int x,y,z;
    while(fscanf(f,"%d %d %d",&x,&y,&z)==3){ bestpath[bestlen++]=(x*NY+y)*NZ+z; }
    fclose(f);
  }
  printf("start incumbent %d\n",bestlen); fflush(stdout);
  nodeLimit=budget;
  int sv0 = startV>=0?startV:0, sv1 = startV>=0?startV+1:N;
  if(!fullSearch) sv1=sv0+1;
  long long t0=nodes;
  for(int sv=sv0;sv<sv1;sv++){
    memset(inS,0,sizeof(inS)); memset(cnt,0,sizeof(cnt)); addable=N;
    path[0]=sv; addv(sv);
    dfs(1);
    remv(sv);
    if(nodes>=nodeLimit) { printf("budget hit at start %d\n",sv); break; }
    if((sv%16)==0){ printf("start %d best %d nodes %lld\n",sv,bestlen,nodes-t0); fflush(stdout); }
  }
  printf("DONE best %d nodes %lld\n",bestlen,nodes-t0);
  FILE*f=fopen(outf,"w");
  for(int i=0;i<bestlen;i++){ int v=bestpath[i];
    int x=v/(NY*NZ), r=v%(NY*NZ), y=r/NZ, z=r%NZ;
    fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
  return 0;
}
