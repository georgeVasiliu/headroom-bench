#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 504
static int adjv[N][6];
static unsigned char inpath[N];
static int cnt[N];
static int buf[2*N];
static int lo, hi;
static uint64_t rs=12345;
static inline uint64_t xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(uint64_t)n);}
static inline int id3(int x,int y,int z){return (x*8+y)*9+z;}
static inline int mlen(){return hi-lo;}
static void build(void){
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int u=id3(x,y,z);int c=0;
    adjv[u][c++]=id3((x+1)%7,y,z); adjv[u][c++]=id3((x+6)%7,y,z);
    adjv[u][c++]=id3(x,(y+1)%8,z); adjv[u][c++]=id3(x,(y+7)%8,z);
    adjv[u][c++]=id3(x,y,(z+1)%9); adjv[u][c++]=id3(x,y,(z+8)%9);
  }
}
static inline void addf(int u){buf[--lo]=u;inpath[u]=1;for(int k=0;k<6;k++)cnt[adjv[u][k]]++;}
static inline void addb(int u){buf[hi++]=u;inpath[u]=1;for(int k=0;k<6;k++)cnt[adjv[u][k]]++;}
static inline void popf(void){int u=buf[lo++];inpath[u]=0;for(int k=0;k<6;k++)cnt[adjv[u][k]]--;}
static inline void popb(void){int u=buf[--hi];inpath[u]=0;for(int k=0;k<6;k++)cnt[adjv[u][k]]--;}
static int check(void){
  int m=mlen(); if(m>N){printf("TOOLONG %d\n",m);return 1;}
  for(int i=0;i<m;i++){int u=buf[lo+i]; if(u<0||u>=N){printf("BADIDX %d %d\n",i,u);return 1;}
    int c=0; for(int k=0;k<6;k++) if(inpath[adjv[u][k]]) c++;
    if(!inpath[u]){printf("NOTINPATH %d\n",u);return 1;}
    if(c!=cnt[u]){printf("CNTMISMATCH i=%d u=%d c=%d cnt=%d m=%d\n",i,u,c,cnt[u],m);return 1;}
    if(i>0){ int ok=0; for(int k=0;k<6;k++) if(adjv[u][k]==buf[lo+i-1]) ok=1; if(!ok){printf("NOTADJ i=%d\n",i);return 1;} }
  }
  for(int v=0;v<N;v++) if(!inpath[v]){ for(int k=0;k<6;k++) if(inpath[adjv[v][k]]){ if(cnt[v]!=1){} } }
  int tot=0; for(int v=0;v<N;v++) tot+=inpath[v]; if(tot!=m){printf("SIZEMISMATCH %d %d\n",tot,m);return 1;}
  return 0;
}
static int candA[8],candB[8];
static inline int ncand(int e,int*out){int c=0;for(int k=0;k<6;k++){int u=adjv[e][k]; if(!inpath[u]&&cnt[u]==1) out[c++]=u;}return c;}
static void extendgreedy(int mode){
  if(mlen()==0){ addf(rnd(N)); }
  for(;;){
    int e1=buf[lo], e2=buf[hi-1];
    int cA=ncand(e1,candA), cB=ncand(e2,candB);
    if(cA==0&&cB==0) break;
    int side;
    if(cA==0) side=1; else if(cB==0) side=0; else side=rnd(2);
    int *cd = side?candB:candA; int nc = side?cB:cA;
    int pick;
    if(mode&1){ pick=rnd(nc); }
    else pick=rnd(nc);
    if(side) addb(cd[pick]); else addf(cd[pick]);
    if(check()){printf("fail after add side=%d\n",side); exit(1);}
  }
}
int main(){
  build(); lo=hi=N; rs=777; int bestlen=0; int bestbuf[N];
  long iter=0, stag=0;
  for(;;){
    if(iter>3000000) break;
    iter++;
    extendgreedy(0);
    int m=mlen();
    if(m>bestlen){bestlen=m; memcpy(bestbuf,buf+lo,sizeof(int)*m); stag=0;}
    else stag++;
    int t;
    if(stag>50000){ t=1+rnd(m/2+2); if(rnd(64)==0){ lo=hi=N; memset(inpath,0,N); memset(cnt,0,sizeof(cnt)); stag=0; if(check()){printf("fail after reset\n");return 1;} continue;} }
    else t=1+rnd(3);
    if(rnd(2)){ for(int i=0;i<t&&mlen()>0;i++)popb(); }
    else { for(int i=0;i<t&&mlen()>0;i++)popf(); }
    if(check()){printf("fail it=%ld t=%d\n",iter,t);return 1;}
  }
  printf("ok best=%d\n",bestlen);
  return 0;
}
