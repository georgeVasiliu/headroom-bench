#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define LAM 2

static int nb[N][6];
static int in[N], deg[N];
static int size_, viol;
static int bestS[N], bestSize;
static double lam=2.0;

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return (unsigned)(rngstate>>11); }
static inline double rndd(void){ return (rnd()&0xFFFFFF)/16777216.0; }

static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }

void build(void){
  int x,y,z,k;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=idx(x,y,z), m=0;
    nb[v][m++]=idx((x+1)%NX,y,z);
    nb[v][m++]=idx((x+NX-1)%NX,y,z);
    nb[v][m++]=idx(x,(y+1)%NY,z);
    nb[v][m++]=idx(x,(y+NY-1)%NY,z);
    nb[v][m++]=idx(x,y,(z+1)%NZ);
    nb[v][m++]=idx(x,y,(z+NZ-1)%NZ);
  }
}

static inline int addViol(int v){
  int d=deg[v], dv=0,k;
  if(d>=3) dv+=d-2;
  for(k=0;k<6;k++){ int u=nb[v][k]; if(in[u]&&deg[u]==2) dv+=1; }
  return dv;
}
static inline int remViol(int v){
  int d=deg[v], dv=0,k;
  if(d>=3) dv-=d-2;
  for(k=0;k<6;k++){ int u=nb[v][k]; if(in[u]&&deg[u]==3) dv-=1; }
  return dv;
}
static inline void doAdd(int v,int dv){
  int k, d=0; in[v]=1; size_++; viol+=dv;
  for(k=0;k<6;k++){ int u=nb[v][k]; if(in[u]){ deg[u]++; d++; } }
  deg[v]=d;
}
static inline void doRem(int v,int dv){
  int k; in[v]=0; size_--; viol+=dv;
  for(k=0;k<6;k++){ int u=nb[v][k]; if(in[u]) deg[u]--; }
  deg[v]=0;
}

int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 10.0;
  long long seed = argc>2? atoll(argv[2]) : 12345;
  rngstate = 88172645463325252ULL ^ (unsigned long long)(seed*2654435761u+1);
  build();
  bestSize=0;
  memset(bestS,0,sizeof(bestS));
  int restart=0;
  clock_t t0=clock();
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>timelimit) break;
    restart++;
    memset(in,0,sizeof(in)); memset(deg,0,sizeof(deg));
    size_=0; viol=0;
    double T=0.55, Tend=0.06;
    long long steps=2000000;
    double tfac=pow(Tend/T, 65536.0/(double)steps);
    for(long long s=0;s<steps;s++){
      if((s&0xFFFF)==0) T*=tfac;
      int v=(int)(rnd()%N);
      if(in[v]){
        int dv=remViol(v);
        double dE = -1.0 - lam*dv;
        if(dE>=0.0 || rndd()<exp(dE/T)) doRem(v,dv);
      } else {
        int dv=addViol(v);
        double dE = 1.0 - lam*dv;
        if(dE>=0.0 || rndd()<exp(dE/T)) doAdd(v,dv);
      }
      if(viol==0 && size_>bestSize){
        bestSize=size_; memcpy(bestS,in,sizeof(in));
        printf("best %d (restart %d step %lld)\n",bestSize,restart,s); fflush(stdout);
      }
    }
  }
  printf("FINAL best %d\n",bestSize);
  FILE*f=fopen("best_set.txt","w");
  for(int v=0;v<N;v++) if(bestS[v]){
    int x=v/(NY*NZ), y=(v/NZ)%NY, z=v%NZ;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
  return 0;
}
