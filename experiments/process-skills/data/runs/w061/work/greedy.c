#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nbr[N][6];
static int path[N], plen;
static unsigned char inpath[N];
static unsigned char cnt[N];
static int best=0, bestpath[N];
static unsigned int rngstate=881726454u;
static inline unsigned int rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate;}

void build(void){
  int d[3]={NX,NY,NZ};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z, k=0;
    int c[3]={x,y,z};
    for(int a=0;a<3;a++){
      int c2[3]; memcpy(c2,c,sizeof c);
      c2[a]=(c[a]+1)%d[a]; nbr[v][k++]=(c2[0]*NY+c2[1])*NZ+c2[2];
      memcpy(c2,c,sizeof c);
      c2[a]=(c[a]+d[a]-1)%d[a]; nbr[v][k++]=(c2[0]*NY+c2[1])*NZ+c2[2];
    }
  }
}

static void savebest(void){
  best=plen; memcpy(bestpath,path,sizeof(int)*plen);
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<plen;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}
  fclose(f);
}

static inline void addv(int v){ path[plen++]=v; inpath[v]=1; for(int k=0;k<6;k++) cnt[nbr[v][k]]++; }
static inline void remv(void){ int v=path[--plen]; inpath[v]=0; for(int k=0;k<6;k++) cnt[nbr[v][k]]--; }

static int vis[N]; static int vismark=0; static int q[N];
/* size of component of v in graph A={u: !inpath[u] && cnt[u]<=1} (v itself allowed even though inpath) */
static int compbound(int v){
  vismark++;
  int qh=0,qt=0; q[qt++]=v; vis[v]=vismark; int c=0;
  while(qh<qt){ int u=q[qh++]; c++;
    for(int k=0;k<6;k++){int w=nbr[u][k];
      if(vis[w]==vismark||inpath[w]||cnt[w]>1) continue;
      vis[w]=vismark; q[qt++]=w;
    }
  }
  return c;
}
static int usablecount(void){
  int c=0; for(int i=0;i<N;i++) if(!inpath[i]&&cnt[i]<=1) c++; return c;
}

int main(int argc,char**argv){
  double secs = argc>1? atof(argv[1]) : 5.0;
  int mode = argc>2? atoi(argv[2]) : 0;
  unsigned int seed = argc>3? (unsigned)atoi(argv[3]) : 1;
  rngstate = seed*2654435761u + 12345u;
  build();
  clock_t t0=clock();
  long long runs=0;
  int histo[N+1]; memset(histo,0,sizeof histo);
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>secs) break;
    plen=0; memset(inpath,0,N); memset(cnt,0,N);
    addv(rnd()%N);
    while(1){
      int v=path[plen-1];
      int cand[6], nc=0;
      for(int k=0;k<6;k++){int u=nbr[v][k]; if(!inpath[u]&&cnt[u]==1) cand[nc++]=u;}
      if(!nc) break;
      int pick=-1, bvsel=-1<<30;
      for(int i=0;i<nc;i++){
        int u=cand[i], sc, bv;
        if(mode==0){ sc=0; for(int j=0;j<6;j++){int w=nbr[u][j]; if(!inpath[w]&&cnt[w]==0&&w!=v) sc++;} bv=1000-sc; }
        else if(mode==1){ sc=0; for(int j=0;j<6;j++){int w=nbr[u][j]; if(!inpath[w]&&cnt[w]==0&&w!=v) sc++;} bv=sc; }
        else if(mode==2){ bv=(int)(rnd()&0x7fffffff); }
        else if(mode==3){ addv(u); bv=compbound(u); remv(); }
        else if(mode==4){ addv(u); bv=usablecount(); remv(); }
        else if(mode==5){ addv(u); bv=compbound(u)+(int)(rnd()%3); remv(); }
        else { bv=(int)(rnd()&0x7fffffff); }
        if(pick<0||bv>bvsel){ pick=i; bvsel=bv; }
      }
      addv(cand[pick]);
    }
    if(plen>best) savebest();
    histo[plen]++;
    runs++;
  }
  fprintf(stderr,"best=%d runs=%lld\n",best,runs);
  int c=0; for(int i=N;i>=0;i--){ if(histo[i]){ fprintf(stderr,"len %d : %d\n",i,histo[i]); if(++c>6)break; } }
  return 0;
}
