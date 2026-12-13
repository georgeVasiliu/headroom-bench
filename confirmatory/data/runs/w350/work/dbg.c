#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define NMAX 600
static int DIM[3], nv;
static int nbr[NMAX][6], nnb[NMAX];
static int inS[NMAX], deg[NMAX];
static int stamp[NMAX], queue[NMAX];
static int curstamp=0;
static int slen=0;
static double LAM=1.0, MU=1.2, NU=1.0;
static void build(void){
  nv=DIM[0]*DIM[1]*DIM[2];
  for(int x=0;x<DIM[0];x++)for(int y=0;y<DIM[1];y++)for(int z=0;z<DIM[2];z++){
    int v=(x*DIM[1]+y)*DIM[2]+z;
    int c[3]={x,y,z}; int nn=0;
    for(int d=0;d<3;d++){ if(DIM[d]<3) continue;
      for(int s=1;s>=-1;s-=2){ int w[3]={c[0],c[1],c[2]}; w[d]=(w[d]+s+DIM[d])%DIM[d];
        int u=(w[0]*DIM[1]+w[1])*DIM[2]+w[2]; nbr[v][nn++]=u; } }
    nnb[v]=nn;
  }
}
static void addv(int u){ inS[u]=1; for(int k=0;k<nnb[u];k++) deg[nbr[u][k]]++; slen++; }
int main(){
  DIM[0]=7;DIM[1]=8;DIM[2]=9; build();
  addv(0); addv(nbr[0][0]); addv(nbr[0][1]);
  printf("slen=%d\n",slen);
  for(int i=0;i<nv;i++) if(inS[i]) printf("v=%d deg=%d nbrs:",i,deg[i]), (void)0;
  int c,cy,dv;
  curstamp++; int comps=0,cyc=0,dvv=0;
  for(int i=0;i<nv;i++){ if(!inS[i]) continue; if(deg[i]>2) dvv+=deg[i]-2;
    if(stamp[i]==curstamp) continue;
    int qh=0,qt=0; queue[qt++]=i; stamp[i]=curstamp; int cnt=1,all2=1;
    while(qh<qt){ int v=queue[qh++]; if(deg[v]!=2) all2=0;
      for(int k=0;k<nnb[v];k++){ int w=nbr[v][k]; if(inS[w]&&stamp[w]!=curstamp){stamp[w]=curstamp;queue[qt++]=w;cnt++;} } }
    comps++; if(all2&&cnt>=3) cyc++; }
  printf("comps=%d cyc=%d dv=%d\n",comps,cyc,dvv);
  return 0;
}
