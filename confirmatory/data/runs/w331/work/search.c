#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV 504
#define MAXP 512

static int nbr[NV][6];
static int arr[2*MAXP];
static int lo, hi;            /* path = arr[lo..hi-1] */
static unsigned char inPath[NV];
static unsigned char deg[NV];
static int bestPath[MAXP];
static int bestLen = 0;
static unsigned long long rs = 0x9E3779B97F4A7C15ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)((xr()>>11)%(unsigned long long)n); }

static int cand[16];
static int cside[16];   /* 0 = front, 1 = back */
static int ncand;

static void buildNbrs(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int k=0;
    nbr[v][k++]=(((x+1)%NX)*NY+y)*NZ+z;
    nbr[v][k++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
    nbr[v][k++]=(x*NY+(y+1)%NY)*NZ+z;
    nbr[v][k++]=(x*NY+(y+NY-1)%NY)*NZ+z;
    nbr[v][k++]=(x*NY+y)*NZ+((z+1)%NZ);
    nbr[v][k++]=(x*NY+y)*NZ+((z+NZ-1)%NZ);
  }
}
static inline void addFront(int v){ inPath[v]=1; arr[--lo]=v; for(int i=0;i<6;i++) deg[nbr[v][i]]++; }
static inline void addBack(int v){ inPath[v]=1; arr[hi++]=v; for(int i=0;i<6;i++) deg[nbr[v][i]]++; }
static inline void popFront(void){ int v=arr[lo++]; inPath[v]=0; for(int i=0;i<6;i++) deg[nbr[v][i]]--; }
static inline void popBack(void){ int v=arr[--hi]; inPath[v]=0; for(int i=0;i<6;i++) deg[nbr[v][i]]--; }
static void reset(void){ lo=hi=MAXP; memset(inPath,0,NV); memset(deg,0,NV); }

static void gather(void){
  ncand=0;
  int a=arr[lo], b=arr[hi-1];
  for(int i=0;i<6;i++){int w=nbr[a][i]; if(!inPath[w]&&deg[w]==1){cand[ncand]=w;cside[ncand]=0;ncand++;}}
  if(hi-lo>1) for(int i=0;i<6;i++){int w=nbr[b][i]; if(!inPath[w]&&deg[w]==1){cand[ncand]=w;cside[ncand]=1;ncand++;}}
}
static int warnsc(int w){
  int c=0;
  for(int j=0;j<6;j++){int u=nbr[w][j]; if(!inPath[u]&&deg[u]==0) c++;}
  return c;
}
static void grow(int mode){
  for(;;){
    gather();
    if(ncand==0) break;
    int pick;
    if(mode==0 || ncand==1) pick=rnd(ncand);
    else if(mode==1){
      int bw=99,bi=0;
      for(int i=0;i<ncand;i++){int c=warnsc(cand[i]); if(c<bw){bw=c;bi=i;}}
      pick=bi;
    } else {
      int sc[16]; for(int i=0;i<ncand;i++) sc[i]=warnsc(cand[i]);
      int bw=99; for(int i=0;i<ncand;i++) if(sc[i]<bw) bw=sc[i];
      int pool[16],np=0; for(int i=0;i<ncand;i++) if(sc[i]<=bw) pool[np++]=i;
      pick=pool[rnd(np)];
    }
    if(cside[pick]==0) addFront(cand[pick]); else addBack(cand[pick]);
  }
}
static void save(const char*out){
  FILE*f=fopen(out,"w");
  for(int i=lo;i<hi;i++){
    int v=arr[i];
    int x=v/(NY*NZ), y=(v/NZ)%NY, z=v%NZ;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}
int main(int argc,char**argv){
  buildNbrs();
  unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345ULL;
  double tl = argc>2?atof(argv[2]):10.0;
  const char*out = argc>3?argv[3]:"/work/best.txt";
  rs = seed*2654435761ULL + 1234567ULL; if(!rs) rs=1;
  clock_t t0=clock();
  long long iters=0;
  while(1){
    iters++;
    if((iters&255)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tl) break;
    }
    int mode = rnd(3);
    int useBest = (bestLen>0) && (rnd(100)<75);
    reset();
    if(useBest){
      int k = 1 + rnd(bestLen>1?bestLen-1:1);
      if(k>bestLen-1) k=bestLen-1;
      if(k<1) k=1;
      for(int i=0;i<k;i++) addBack(bestPath[i]);
    } else {
      addBack(rnd(NV));
    }
    grow(mode);
    int plen=hi-lo;
    if(plen>bestLen){
      bestLen=plen;
      memcpy(bestPath,arr+lo,sizeof(int)*plen);
      save(out);
      fprintf(stderr,"iter %lld best %d\n",iters,bestLen);
    }
  }
  printf("BEST %d iters %lld\n",bestLen,iters);
  return 0;
}
