#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define XD 7
#define YD 8
#define ZD 9
#define N (XD*YD*ZD)
static int nbr[N][6];
static int pos[N], cnt[N];
static int buf[2*N];
static int lo,hi;
static uint64_t rs;
static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int vid(int x,int y,int z){return (x*YD+y)*ZD+z;}
static void build(){
  for(int x=0;x<XD;x++)for(int y=0;y<YD;y++)for(int z=0;z<ZD;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%XD,y,z); nbr[v][k++]=vid((x+XD-1)%XD,y,z);
    nbr[v][k++]=vid(x,(y+1)%YD,z); nbr[v][k++]=vid(x,(y+YD-1)%YD,z);
    nbr[v][k++]=vid(x,y,(z+1)%ZD); nbr[v][k++]=vid(x,y,(z+ZD-1)%ZD);
  }
}
static void add_back(int v){pos[v]=hi;buf[hi++]=v;for(int i=0;i<6;i++)cnt[nbr[v][i]]++;}
static void add_front(int v){pos[v]=--lo;buf[lo]=v;for(int i=0;i<6;i++)cnt[nbr[v][i]]++;}
static void rem_back(){int v=buf[--hi];pos[v]=-1;for(int i=0;i<6;i++)cnt[nbr[v][i]]--;}
static void rem_front(){int v=buf[lo++];pos[v]=-1;for(int i=0;i<6;i++)cnt[nbr[v][i]]--;}
static int best=0,bestbuf[N];
static void saveres(){int m=hi-lo;if(m>best){best=m;memcpy(bestbuf,buf+lo,m*sizeof(int));}}
// warnsdorff extension; side: 0 back 1 front. returns 1 if extended
static int extend(int side){
  int end = side? buf[lo] : buf[hi-1];
  int cand[6],sc[6],nc=0;
  for(int i=0;i<6;i++){
    int u=nbr[end][i];
    if(pos[u]>=0||cnt[u]>1)continue;
    int s=0;
    for(int j=0;j<6;j++){int w=nbr[u][j]; if(pos[w]<0&&cnt[w]==0)s++;}
    cand[nc]=u;sc[nc]=s;nc++;
  }
  if(!nc)return 0;
  int mn=99;for(int i=0;i<nc;i++)if(sc[i]<mn)mn=sc[i];
  int pick[6],np=0;for(int i=0;i<nc;i++)if(sc[i]==mn)pick[np++]=cand[i];
  int u=pick[rnd()%np];
  if(side)add_front(u);else add_back(u);
  return 1;
}
int main(int argc,char**argv){
  long runs=atol(argv[1]); rs=argc>2?strtoull(argv[2],0,10):12345;
  build();
  for(int i=0;i<N;i++)pos[i]=-1;
  for(long r=0;r<runs;r++){
    lo=hi=N;
    int s=rnd()%N;
    add_back(s);
    int ok=1;
    while(ok){ok=0; if(extend(1))ok=1; if(extend(0))ok=1;}
    saveres();
    for(int i=lo;i<hi;i++){int v=buf[i];pos[v]=-1;for(int j=0;j<6;j++)cnt[nbr[v][j]]--;}
  }
  printf("best %d\n",best);
  return 0;
}
