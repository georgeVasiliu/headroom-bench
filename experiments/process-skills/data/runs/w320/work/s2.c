#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define XD 7
#define YD 8
#define ZD 9
#define N (XD*YD*ZD)
static int nbr[N][6];
static int pos[N],cnt[N];
static int P[N],m;
static uint64_t rs;
static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int vid(int x,int y,int z){return (x*YD+y)*ZD+z;}
static void build(){for(int x=0;x<XD;x++)for(int y=0;y<YD;y++)for(int z=0;z<ZD;z++){int v=vid(x,y,z),k=0;
 nbr[v][k++]=vid((x+1)%XD,y,z);nbr[v][k++]=vid((x+XD-1)%XD,y,z);nbr[v][k++]=vid(x,(y+1)%YD,z);nbr[v][k++]=vid(x,(y+YD-1)%YD,z);nbr[v][k++]=vid(x,y,(z+1)%ZD);nbr[v][k++]=vid(x,y,(z+ZD-1)%ZD);}}
static void clear(){for(int i=0;i<N;i++){pos[i]=-1;cnt[i]=0;}m=0;}
static void add(int v){pos[v]=m;P[m++]=v;for(int j=0;j<6;j++)cnt[nbr[v][j]]++;}
static void rev(){for(int i=0;i<m/2;i++){int a=P[i],b=P[m-1-i];P[i]=b;P[m-1-i]=a;pos[a]=m-1-i;pos[b]=i;}}
// extension with direction persistence. dir = last direction index (0..5) or -1
static int extp(int *dirp, int straightpct){
  int v=P[m-1];
  int cand[6],sc[6],nc=0;
  for(int j=0;j<6;j++){int u=nbr[v][j];if(pos[u]>=0||cnt[u]>1)continue;
    int s=0;for(int k=0;k<6;k++){int w=nbr[u][k];if(pos[w]<0&&cnt[w]==0)s++;}
    cand[nc]=u;sc[nc]=s;nc++;}
  if(!nc)return 0;
  int pick=-1;
  if(*dirp>=0 && (int)(rnd()%100)<straightpct){
    for(int i=0;i<nc;i++)if(nbr[v][*dirp]==cand[i]){pick=i;break;}
  }
  if(pick<0){
    int mn=99;for(int i=0;i<nc;i++)if(sc[i]<mn)mn=sc[i];
    int pk[6],np=0;for(int i=0;i<nc;i++)if(sc[i]==mn)pk[np++]=i;
    pick=pk[rnd()%np];
  }
  int u=cand[pick];
  for(int j=0;j<6;j++)if(nbr[v][j]==u){*dirp=j;break;}
  add(u);return 1;
}
int main(int argc,char**argv){
  long runs=atol(argv[1]); int sp=atoi(argv[2]); rs=atoi(argv[3]);
  build();clear();
  int best=0,bestp[N];
  for(long r=0;r<runs;r++){
    clear();int d=-1;add(rnd()%N);
    while(extp(&d,sp));
    for(int t=0;t<30;t++){rev();d=-1;int e=0;while(extp(&d,sp))e=1;if(!e&&t>2)break;}
    if(m>best){best=m;memcpy(bestp,P,m*sizeof(int));}
  }
  printf("sp=%d best=%d\n",sp,best);
  FILE*f=fopen("best_g2.txt","w");for(int i=0;i<best;i++){int v=bestp[i];fprintf(f,"%d %d %d\n",v/(YD*ZD),(v/ZD)%YD,v%ZD);}fclose(f);
  return 0;
}
