#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int D0,D1,D2,N;
#define MAXN 2000
static int nbr[MAXN][6],deg[MAXN];
static inline int vid(int x,int y,int z){return (x*D1+y)*D2+z;}
static void coord(int v,int*c){int z=v%D2;int t=v/D2;int y=t%D1;int x=t/D1;c[0]=x;c[1]=y;c[2]=z;}
static int pos[MAXN];
static int buf[2*MAXN],lo,hi; /* path = buf[lo..hi-1] */
static int bestlen=0,best[MAXN];
static clock_t t0; static double tlim;
static long nodes=0;
static int stopped=0;
static void build(void){N=D0*D1*D2;
  for(int v=0;v<N;v++){int c[3];coord(v,c);int k=0;
    for(int a=0;a<3;a++){ if(D2==1&&a==2)break; int d=(a==0)?D0:((a==1)?D1:D2);
      int c2[3]={c[0],c[1],c[2]};c2[a]=(c[a]+1)%d;nbr[v][k++]=vid(c2[0],c2[1],c2[2]);
      c2[a]=(c[a]-1+d)%d;nbr[v][k++]=vid(c2[0],c2[1],c2[2]);}
    deg[v]=k;}
}
static int len(){return hi-lo;}
static void record(void){int L=len(); if(L>bestlen){bestlen=L;memcpy(best,buf+lo,sizeof(int)*L);
   fprintf(stderr,"best %d\n",bestlen);}
}
/* try extending at both ends; minv = minimum vertex allowed (path built from its min) */
static int cbuf[MAXN];
static void dfs(int minv){
  if(stopped)return;
  if((++nodes&4095)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim){stopped=1;return;} }
  record();
  int ends[2]={buf[hi-1],buf[lo]};
  for(int e=0;e<2;e++){
    int v=ends[e];int nc=0;
    for(int i=0;i<deg[v];i++){int w=nbr[v][i];if(pos[w]>=0||w<minv)continue;
      int cnt=0;for(int j=0;j<deg[w];j++)if(pos[nbr[w][j]]>=0)cnt++;
      if(cnt==1)cbuf[nc++]=w;}
    int lc[6];for(int i=0;i<nc;i++)lc[i]=cbuf[i];
    for(int i=0;i<nc;i++){int w=lc[i];
      /* recompute validity: cbuf may be stale after recursion; check again */
      if(pos[w]>=0)continue;
      int cnt=0;for(int j=0;j<deg[w];j++)if(pos[nbr[w][j]]>=0)cnt++;
      if(cnt!=1)continue;
      pos[w]=1;
      if(e==0){buf[hi++]=w;dfs(minv);hi--;}
      else{buf[--lo]=w;dfs(minv);lo++;}
      pos[w]=-1;
      if(stopped)return;
    }
  }
}
int main(int argc,char**argv){
  D0=atoi(argv[1]);D1=atoi(argv[2]);D2=atoi(argv[3]);tlim=atof(argv[4]);
  build();t0=clock();
  for(int i=0;i<N;i++)pos[i]=-1;
  for(int s=0;s<N&&!stopped;s++){
    lo=MAXN;hi=MAXN;buf[hi++]=s;pos[s]=1;
    dfs(s);
    pos[s]=-1;
  }
  printf("n=%d exact=%d nodes=%ld stopped=%d\n",N,bestlen,nodes,stopped);
  if(argc>5){FILE*f=fopen(argv[5],"w");for(int i=0;i<bestlen;i++){int c[3];coord(best[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}fclose(f);}
  return 0;
}
