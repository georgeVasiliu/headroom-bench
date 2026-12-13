#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
int A,B,N;
int nb[80][4];
unsigned char inpath[80]; int path[80],plen;
int best; int bestpath[80]; long long nodes,nodelimit;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static inline int degp(int c){int d=0;for(int i=0;i<4;i++)d+=inpath[nb[c][i]];return d;}
void dfs(void){
  if(plen>best){best=plen;memcpy(bestpath,path,best*4);}
  if(nodes++>nodelimit)return;
  int a=path[0],b=path[plen-1];
  int ca[4],na=0,cb[4],nbb=0;
  for(int i=0;i<4;i++){int c=nb[a][i];if(!inpath[c]&&degp(c)==1)ca[na++]=c;}
  if(plen>1)for(int i=0;i<4;i++){int c=nb[b][i];if(!inpath[c]&&degp(c)==1)cb[nbb++]=c;}
  if(!na&&!nbb)return;
  int first = (nbb<na);
  for(int e=0;e<2;e++){
    int end=(e==0)?first:1-first; int*cc=end?cb:ca; int n=end?nbb:na;
    if(!n)continue;
    for(int i=n-1;i>0;i--){int j=rnd(i+1);int t=cc[i];cc[i]=cc[j];cc[j]=t;}
    for(int i=0;i<n;i++){int c=cc[i];inpath[c]=1;
      if(end){path[plen++]=c;dfs();plen--;} else {memmove(path+1,path,plen*4);path[0]=c;plen++;dfs();plen--;memmove(path,path+1,plen*4);}
      inpath[c]=0; if(nodes>nodelimit)return;}
  }
}
int main(int argc,char**argv){
  A=atoi(argv[1]);B=atoi(argv[2]);double tlim=atof(argv[3]);nodelimit=atoll(argv[4]);
  N=A*B;
  for(int y=0;y<B;y++)for(int x=0;x<A;x++){int v=x+A*y;nb[v][0]=((x+1)%A)+A*y;nb[v][1]=((x+A-1)%A)+A*y;nb[v][2]=x+A*((y+1)%B);nb[v][3]=x+A*((y+B-1)%B);}
  clock_t t0=clock();long long r=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    memset(inpath,0,sizeof inpath);plen=1;path[0]=rnd(N);inpath[path[0]]=1;nodes=0;dfs();r++;
  }
  printf("%dx%d best %d restarts %lld\n",A,B,best,r);
  return 0;
}
