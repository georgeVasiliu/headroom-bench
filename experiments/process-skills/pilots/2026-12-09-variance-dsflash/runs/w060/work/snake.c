#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

int NB[NV][6];
int degS[NV];
int inS[NV];
int path[NV], plen;
int best[NV], bestlen;
unsigned long long rs = 88172645463325252ULL;

static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)rs; }

static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

void initg(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), c=0;
    NB[v][c++]=vid((x+1)%NX,y,z);
    NB[v][c++]=vid((x+NX-1)%NX,y,z);
    NB[v][c++]=vid(x,(y+1)%NY,z);
    NB[v][c++]=vid(x,(y+NY-1)%NY,z);
    NB[v][c++]=vid(x,y,(z+1)%NZ);
    NB[v][c++]=vid(x,y,(z+NZ-1)%NZ);
  }
}

static inline void addv(int v){ inS[v]=1; for(int i=0;i<6;i++) degS[NB[v][i]]++; }
static inline void remv(int v){ inS[v]=0; for(int i=0;i<6;i++) degS[NB[v][i]]--; }

void savebest(const char* fn){
  FILE* f=fopen(fn,"w");
  for(int i=0;i<bestlen;i++){
    int v=best[i];
    int z=v%NZ, y=(v/NZ)%NY, x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

/* greedy extension with warnsdorff, from both ends */
void greedy(int start){
  plen=0;
  memset(inS,0,sizeof(inS)); memset(degS,0,sizeof(degS));
  path[plen++]=start; addv(start);
  while(1){
    int fe=path[0], be=path[plen-1];
    int cand[6], nc=0;
    int cf[6], ncf=0, cb[6], ncb=0;
    for(int i=0;i<6;i++){int u=NB[fe][i]; if(!inS[u]&&degS[u]==1) cf[ncf++]=u;}
    for(int i=0;i<6;i++){int u=NB[be][i]; if(!inS[u]&&degS[u]==1) cb[ncb++]=u;}
    if(ncf==0&&ncb==0) break;
    int atfront;
    if(ncf==0) atfront=0;
    else if(ncb==0) atfront=1;
    else {
      if(rnd()&1) atfront=1; else atfront=0;
    }
    int* cl = atfront?cf:cb; int ncl = atfront?ncf:ncb;
    /* pick min warnsdorff */
    int bestu=-1, bestw=1000, ties=0;
    for(int i=0;i<ncl;i++){
      int u=cl[i], w=0;
      for(int j=0;j<6;j++){int t=NB[u][j]; if(!inS[t]&&degS[t]==0) w++;}
      if(w<bestw){bestw=w;bestu=u;ties=1;}
      else if(w==bestw){ ties++; if((rnd()%(unsigned)ties)==0) bestu=u; }
    }
    if(atfront){ memmove(path+1,path,plen*sizeof(int)); path[0]=bestu; }
    else path[plen]=bestu;
    plen++; addv(bestu);
  }
  if(plen>bestlen){ bestlen=plen; memcpy(best,path,plen*sizeof(int)); }
}

int main(int argc,char**argv){
  initg();
  double tlim = argc>1?atof(argv[1]):10.0;
  clock_t t0=clock();
  long iters=0;
  while(1){
    if((iters&63)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim) break;
    }
    iters++;
    int start = rnd()%NV;
    greedy(start);
  }
  printf("iters=%ld bestlen=%d\n",iters,bestlen);
  savebest("/work/best.txt");
  return 0;
}
