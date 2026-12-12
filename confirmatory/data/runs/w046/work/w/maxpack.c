#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 16
static int shp[8][7][2]; static int nsh=0;
static int W,H;
static unsigned long long full;
static int plcnt[8];
static unsigned int plm[4096]; static int npl;
static int best; static long nodes; static long nodelim=200000000;
static double t0; static double tlim=1e9;
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static void dfs(unsigned long long occ,int cnt){
  nodes++;
  if((nodes&1023)==0 && now()-t0>tlim) return;
  int rem=__builtin_popcountll(full&~occ);
  if(cnt + rem/7 <= best) return;
  if(cnt>best){best=cnt;}
  int i=0; while(occ>>i&1) i++;
  /* try placements covering i */
  for(int p=0;p<npl;p++){
    unsigned int m=plm[p];
    if(!(m>>i&1)) continue;
    if(m&occ) continue;
    dfs(occ|m,cnt+1);
  }
  /* hole */
  dfs(occ|(1ULL<<i),cnt);
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]); tlim=argc>3?atof(argv[3]):60;
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  for(int rot=0;rot<4;rot++){
    int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    for(int r=0;r<rot;r++) for(int i=0;i<7;i++){int a=cur[i][0],b=cur[i][1];cur[i][0]=b;cur[i][1]=-a;}
    for(int mir=0;mir<2;mir++){
      int s[7][2]; for(int i=0;i<7;i++){s[i][0]=mir?-cur[i][0]:cur[i][0];s[i][1]=cur[i][1];}
      int mx=100,my=100; for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}
      for(int i=0;i<7;i++){s[i][0]-=mx;s[i][1]-=my;}
      int dup=0; for(int q=0;q<nsh;q++){int c=0;for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(shp[q][i][0]==s[j][0]&&shp[q][i][1]==s[j][1])c++; if(c==7){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){shp[nsh][i][0]=s[i][0];shp[nsh][i][1]=s[i][1];}nsh++;}
    }
  }
  npl=0;
  for(int s=0;s<nsh;s++){
    int sw=0,sh=0; for(int i=0;i<7;i++){if(shp[s][i][0]>sw)sw=shp[s][i][0];if(shp[s][i][1]>sh)sh=shp[s][i][1];}
    for(int dx=0;dx+sw<W;dx++)for(int dy=0;dy+sh<H;dy++){
      unsigned int m=0; for(int i=0;i<7;i++) m|=1u<<((dy+shp[s][i][1])*W+(dx+shp[s][i][0]));
      plm[npl]=m; npl++;
    }
  }
  full=(1ULL<<(W*H))-1;
  best=0; nodes=0; t0=now();
  dfs(0,0);
  printf("W=%d H=%d area=%d ub=%d best=%d nodes=%ld time=%.1f\n",W,H,W*H,W*H/7,best,nodes,now()-t0);
  return 0;
}
