#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int shp[8][7][2]; static int nsh=0;
static int W,H;
static unsigned long long fullA,fullB;
static unsigned long long plA[8192],plB[8192]; static int npl;
static int best; static long nodes; static double t0,tlim;
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static int timedout;
static void dfs(unsigned long long A,unsigned long long B,int cnt){
  if(timedout) return;
  nodes++;
  if((nodes&1023)==0 && now()-t0>tlim){timedout=1;return;}
  int rem=__builtin_popcountll(fullA&~A)+__builtin_popcountll(fullB&~B);
  if(cnt + rem/7 <= best) return;
  if(cnt>best) best=cnt;
  int i=0; while((A>>i&1)) i++;
  if(i>=64){i=64; while((B>>(i-64))&1) i++;}
  for(int p=0;p<npl;p++){
    unsigned long long m;
    if(i<64){ m=plA[p]; if(!(m>>i&1)) continue; if(m&A) continue; if(plB[p]&B) continue; dfs(A|m,B|plB[p],cnt+1);}
    else { int j=i-64; m=plB[p]; if(!(m>>j&1)) continue; if(plA[p]&A) continue; if(m&B) continue; dfs(A|plA[p],B|m,cnt+1);}
  }
  if(i<64) dfs(A|(1ULL<<i),B,cnt); else dfs(A,B|(1ULL<<(i-64)),cnt);
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]); tlim=argc>3?atof(argv[3]):20;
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
      unsigned long long A=0,B=0;
      for(int i=0;i<7;i++){int idx=(dy+shp[s][i][1])*W+(dx+shp[s][i][0]); if(idx<64)A|=1ULL<<idx; else B|=1ULL<<(idx-64);}
      plA[npl]=A;plB[npl]=B;npl++;
    }
  }
  int n=W*H;
  fullA = n>=64? ~0ULL : ((1ULL<<n)-1);
  fullB = n>64? ((1ULL<<(n-64))-1) : 0;
  best=0; nodes=0; timedout=0; t0=now();
  dfs(0,0,0);
  printf("%dx%d area=%d ub=%d best=%d dens=%.3f nodes=%ld t=%.1f%s\n",W,H,W*H,W*H/7,best,best*7.0/(W*H),nodes,now()-t0,timedout?" (TIMEOUT)":"");
  return 0;
}
