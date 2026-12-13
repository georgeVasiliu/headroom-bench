#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 504
#define BS 1024
#define BM (BS-1)
static int adjv[N][6];
static unsigned char inpath[N];
static int cnt[N];
static int buf[BS];
static int lo, hi;              /* unbounded, masked when indexing */
static int bestlen=0;
static int bestbuf[N];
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
static inline void addf(int u){lo--;buf[lo&BM]=u;inpath[u]=1;for(int k=0;k<6;k++)cnt[adjv[u][k]]++;}
static inline void addb(int u){buf[hi&BM]=u;hi++;inpath[u]=1;for(int k=0;k<6;k++)cnt[adjv[u][k]]++;}
static inline void popf(void){int u=buf[lo&BM];lo++;inpath[u]=0;for(int k=0;k<6;k++)cnt[adjv[u][k]]--;}
static inline void popb(void){hi--;int u=buf[hi&BM];inpath[u]=0;for(int k=0;k<6;k++)cnt[adjv[u][k]]--;}

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestlen;i++){int u=bestbuf[i];int z=u%9,y=(u/9)%8,x=u/72;fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}


static void rebuild_from_best(void){
  lo=hi=0; memset(inpath,0,N); memset(cnt,0,sizeof(cnt));
  for(int i=0;i<bestlen;i++) addb(bestbuf[i]);
}
static int candA[8],candB[8];
static inline int ncand(int e,int*out){
  int c=0;
  for(int k=0;k<6;k++){int u=adjv[e][k]; if(!inpath[u]&&cnt[u]==1) out[c++]=u;}
  return c;
}
static inline int wdorff(int u){
  int c=0;
  for(int k=0;k<6;k++){int w=adjv[u][k]; if(!inpath[w]&&cnt[w]==0) c++;}
  return c;
}

static void extendgreedy(int mode){
  if(mlen()==0){ lo=hi=0; addf(rnd(N)); }
  for(;;){
    int e1=buf[lo&BM], e2=buf[(hi-1)&BM];
    int cA=ncand(e1,candA), cB=ncand(e2,candB);
    if(cA==0&&cB==0) break;
    int side;
    if(cA==0) side=1; else if(cB==0) side=0;
    else if(mode&4){ side = (cA<cB)?0:1; }
    else side=rnd(2);
    int *cd = side?candB:candA; int nc = side?cB:cA;
    int pick;
    if(mode&1){
      int bw=1<<30, cm=0;
      for(int i=0;i<nc;i++){int w=wdorff(cd[i]); if(w<bw){bw=w;pick=i;cm=1;} else if(w==bw){cm++; if(rnd(cm)==0)pick=i;}}
    } else pick=rnd(nc);
    if(side) addb(cd[pick]); else addf(cd[pick]);
  }
}

int main(int argc,char**argv){
  double TL=atof(argv[1]);
  rs=strtoull(argv[2],0,10)*6364136223846793005ULL+1442695040888963407ULL;
  if(!rs) rs=88172645463325252ULL;
  int T=atoi(argv[3]);
  int mode=atoi(argv[4]);
  const char*fn=argv[5];
  build();
  lo=hi=0;
  int delta=atoi(argv[6]);
  clock_t t0=clock();
  long iter=0, stag=0; int curlen=0;
  for(;;){
    if((iter&63)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>TL)break; }
    iter++;
    extendgreedy(mode);
    int m=mlen();
    if(m>bestlen){bestlen=m; for(int i=0;i<m;i++) bestbuf[i]=buf[(lo+i)&BM]; save(fn); stag=0; curlen=m;}
    else if(m+delta<curlen){ rebuild_from_best(); curlen=bestlen; stag++; }
    else { curlen=m; stag++; }
    int t;
    if(stag>20000){ t=1+rnd(bestlen/2+2); stag=0; if(rnd(32)==0){ lo=hi=0; memset(inpath,0,N); memset(cnt,0,sizeof(cnt)); curlen=0; continue;} }
    else t=1+rnd(T);
    if(rnd(2)){ for(int i=0;i<t&&mlen()>0;i++)popb(); }
    else { for(int i=0;i<t&&mlen()>0;i++)popf(); }
  }
  fprintf(stderr,"best %d iters %ld\n",bestlen,iter);
  return 0;
}
