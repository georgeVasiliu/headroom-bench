#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int nbr[N][6];
static int best=0, bestpath[N];
static unsigned int rngstate=881726454u;
static inline unsigned int rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate;}
static void build(void){
  int d[3]={NX,NY,NZ};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z,k=0; int c[3]={x,y,z};
    for(int a=0;a<3;a++){ int c2[3]; memcpy(c2,c,sizeof c); c2[a]=(c[a]+1)%d[a]; nbr[v][k++]=(c2[0]*NY+c2[1])*NZ+c2[2];
      memcpy(c2,c,sizeof c); c2[a]=(c[a]+d[a]-1)%d[a]; nbr[v][k++]=(c2[0]*NY+c2[1])*NZ+c2[2]; }
  }
}
static void savebest(void){ FILE*f=fopen("best.txt","w"); for(int i=0;i<best;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);} fclose(f); }
static int path[N],plen; static unsigned char inpath[N],cnt[N];
static long long nodes=0,nodelimit=0;
static int mode,noise;
static inline void addv(int v){ path[plen++]=v; inpath[v]=1; for(int k=0;k<6;k++) cnt[nbr[v][k]]++; }
static inline void remv(void){ int v=path[--plen]; inpath[v]=0; for(int k=0;k<6;k++) cnt[nbr[v][k]]--; }
static void dfs(void){
  nodes++;
  if(plen>best){best=plen;memcpy(bestpath,path,sizeof(int)*plen);savebest();}
  if(nodes>nodelimit) return;
  int v=path[plen-1];
  int cand[6],sc[6],nc=0;
  for(int k=0;k<6;k++){int u=nbr[v][k]; if(!inpath[u]&&cnt[u]==1){
    int s=0; for(int j=0;j<6;j++){int w=nbr[u][j]; if(!inpath[w]&&cnt[w]==0&&w!=v) s++;}
    cand[nc]=u;sc[nc]=s;nc++; }}
  for(int i=0;i<nc;i++)for(int j=i+1;j<nc;j++){
    int sw;
    if(mode==0) sw=(sc[j]<sc[i]);
    else if(mode==1) sw=(rnd()&1);
    else { int a=sc[i]*(noise+1)+(int)(rnd()%(noise+1)), b=sc[j]*(noise+1)+(int)(rnd()%(noise+1)); sw=(b<a); }
    if(sc[i]==sc[j]&&mode==0) sw=(rnd()&1);
    if(sw){int t=cand[i];cand[i]=cand[j];cand[j]=t;t=sc[i];sc[i]=sc[j];sc[j]=t;}
  }
  for(int i=0;i<nc;i++){ addv(cand[i]); dfs(); remv(); if(nodes>nodelimit) return; }
}
static void reset(void){ plen=0; memset(inpath,0,N); memset(cnt,0,N); }

int main(int argc,char**argv){
  double secs=argc>1?atof(argv[1]):10.0;
  long long perrun=argc>2?atoll(argv[2]):20000;
  mode=argc>3?atoi(argv[3]):2;
  noise=argc>4?atoi(argv[4]):2;
  rngstate=(argc>5?(unsigned)atoi(argv[5]):1)*2654435761u+13;
  build();
  /* initial: random greedy restarts */
  clock_t t0=clock();
  long long iters=0;
  while(((double)(clock()-t0)/CLOCKS_PER_SEC)<secs){
    reset();
    int L;
    if(best<20) L=0;
    else {
      /* random prefix length of bestpath, occasionally from scratch */
      int r=rnd()%100;
      if(r<8) L=0;
      else { int span=best-8; if(span<1) span=1; L=1+(int)(rnd()%(unsigned)span); }
    }
    for(int i=0;i<L;i++) addv(bestpath[i]);
    if(L==0) addv(rnd()%N);
    nodelimit=nodes+perrun;
    dfs();
    iters++;
  }
  fprintf(stderr,"best=%d nodes=%lld iters=%lld\n",best,nodes,iters);
  savebest();
  return 0;
}
