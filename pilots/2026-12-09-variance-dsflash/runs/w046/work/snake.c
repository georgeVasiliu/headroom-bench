#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define MAXL 600

int adj[N][6];
int pos[N], path[MAXL], best[MAXL], bestlen=0, curlen=0;
int nbp[N];
long long nodes=0, nodelimit=0;
unsigned int rngstate=12345;
static inline unsigned int rnd(){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>17; rngstate ^= rngstate<<5; return rngstate; }

static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

void build(void){
  int d[3]={NX,NY,NZ};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), c=0;
    int p[3]={x,y,z};
    for(int k=0;k<3;k++)for(int s=-1;s<=1;s+=2){
      int q[3]={p[0],p[1],p[2]};
      q[k]=(q[k]+s+d[k])%d[k];
      adj[v][c++]=vid(q[0],q[1],q[2]);
    }
  }
}

void savebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestlen;i++){
    int v=best[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

void addv(int w){
  pos[w]=curlen; path[curlen++]=w;
  for(int i=0;i<6;i++){int u=adj[w][i]; if(pos[u]<0) nbp[u]++;}
}
void remv(int w){
  curlen--; pos[w]=-1;
  for(int i=0;i<6;i++){int u=adj[w][i]; if(pos[u]<0) nbp[u]--;}
}

int dfs(int v,int limit){
  if(curlen>bestlen){ bestlen=curlen; memcpy(best,path,sizeof(int)*curlen); }
  if(curlen==limit) return 1;
  if(++nodes>nodelimit) return 2;
  int cand[6],key[6],nc=0;
  for(int i=0;i<6;i++){
    int w=adj[v][i];
    if(pos[w]<0 && nbp[w]==1){
      int s=0;
      for(int j=0;j<6;j++){int u=adj[w][j]; if(pos[u]<0 && nbp[u]==1) s++;}
      cand[nc]=w; key[nc]=s; nc++;
    }
  }
  // insertion sort by key with random tiebreak
  for(int i=1;i<nc;i++){
    int c=cand[i],k=key[i],j=i-1;
    while(j>=0 && (key[j]>k || (key[j]==k && (rnd()&1)))){ cand[j+1]=cand[j]; key[j+1]=key[j]; j--; }
    cand[j+1]=c; key[j+1]=k;
  }
  for(int i=0;i<nc;i++){
    addv(cand[i]);
    int r=dfs(cand[i],limit);
    remv(cand[i]);
    if(r==1) return 1;
    if(r==2) return 2;
  }
  return 0;
}

int main(int argc,char**argv){
  build();
  nodelimit = atoll(argv[1]);
  rngstate = (unsigned)atoi(argv[2])*2654435761u+1;
  int limit = atoi(argv[3]);
  const char* out = argc>4? argv[4] : "best.txt";
  for(int i=0;i<N;i++){pos[i]=-1;nbp[i]=0;}
  // start
  int st = rnd()%N;
  pos[st]=0; path[0]=st; curlen=1;
  for(int i=0;i<6;i++) nbp[adj[st][i]]++;
  nodes=0;
  dfs(st,limit);
  savebest(out);
  printf("best %d nodes %lld\n",bestlen,nodes);
  return 0;
}
