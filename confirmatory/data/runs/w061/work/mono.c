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
static unsigned int rngstate=1234567u;
static inline unsigned int rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate;}

static void build(void){
  int d[3]={NX,NY,NZ};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z,k=0; int c[3]={x,y,z};
    for(int a=0;a<3;a++){ int c2[3]; memcpy(c2,c,sizeof c); c2[a]=(c[a]+1)%d[a]; nbr[v][k++]=(c2[0]*NY+c2[1])*NZ+c2[2];
      memcpy(c2,c,sizeof c); c2[a]=(c[a]+d[a]-1)%d[a]; nbr[v][k++]=(c2[0]*NY+c2[1])*NZ+c2[2]; }
  }
}
static void savebest(void){ FILE*f=fopen("mono.txt","w"); for(int i=0;i<best;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);} fclose(f); }

/* positions along path; step set: bitmask of allowed directions
   dir 0..5: 0=+x,1=-x,2=+y,3=-y,4=+z,5=-z  (as built by build()) */
static int path[N],plen; static unsigned char inpath[N]; static unsigned char cnt[N];
static long long nodes=0, nodelimit=0;
static int allowmask;
static inline void addv(int v){ path[plen++]=v; inpath[v]=1; for(int k=0;k<6;k++) cnt[nbr[v][k]]++; }
static inline void remv(void){ int v=path[--plen]; inpath[v]=0; for(int k=0;k<6;k++) cnt[nbr[v][k]]--; }

static void dfs(void){
  nodes++;
  if(plen>best){best=plen;memcpy(bestpath,path,sizeof(int)*plen);savebest();}
  if(nodes>nodelimit) return;
  int v=path[plen-1];
  int cand[6],nc=0;
  for(int k=0;k<6;k++){ if(!((allowmask>>k)&1)) continue; int u=nbr[v][k]; if(!inpath[u]&&cnt[u]==1) cand[nc++]=u; }
  for(int i=0;i<nc;i++)for(int j=i+1;j<nc;j++){ if(rnd()&1){int t=cand[i];cand[i]=cand[j];cand[j]=t;} }
  for(int i=0;i<nc;i++){ addv(cand[i]); dfs(); remv(); if(nodes>nodelimit) return; }
}

int main(int argc,char**argv){
  double secs=argc>1?atof(argv[1]):5.0;
  long long perrun=argc>2?atoll(argv[2]):100000;
  allowmask=argc>3?atoi(argv[3]):0x7;  /* default +x,+y,+z */
  rngstate=(argc>4?(unsigned)atoi(argv[4]):1)*2654435761u+11;
  build();
  clock_t t0=clock(); long long runs=0;
  while(((double)(clock()-t0)/CLOCKS_PER_SEC)<secs){
    plen=0;memset(inpath,0,N);memset(cnt,0,N);
    addv(rnd()%N);
    nodelimit=nodes+perrun;
    dfs();
    runs++;
  }
  fprintf(stderr,"mask=%x best=%d nodes=%lld runs=%lld\n",allowmask,best,nodes,runs);
  return 0;
}
