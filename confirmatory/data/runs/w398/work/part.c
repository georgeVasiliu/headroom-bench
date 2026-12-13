#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define X 7
#define Y 8
#define M (X*Y)
int adj[M][4];
static inline int id(int x,int y){return x*Y+y;}
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
void build(){for(int x=0;x<X;x++)for(int y=0;y<Y;y++){int v=id(x,y),k=0;adj[v][k++]=id((x+1)%X,y);adj[v][k++]=id((x+X-1)%X,y);adj[v][k++]=id(x,(y+1)%Y);adj[v][k++]=id(x,(y+Y-1)%Y);}}
unsigned char col[M];
int visited[M],queue[M];
int penalty(){
  int total=0;
  for(int c=0;c<2;c++){
    int size=0,excess=0,edges=0,comps=0;
    for(int v=0;v<M;v++)visited[v]=0;
    for(int v=0;v<M;v++) if(col[v]==c){
      size++; int d=0;
      for(int k=0;k<4;k++) if(col[adj[v][k]]==c)d++;
      if(d>2)excess+=d-2;
      edges+=d;
    }
    edges/=2;
    // components
    for(int v=0;v<M;v++) if(col[v]==c&&!visited[v]){
      comps++;int qh=0,qt=0;queue[qt++]=v;visited[v]=1;
      while(qh<qt){int u=queue[qh++];for(int k=0;k<4;k++){int w=adj[u][k];if(col[w]==c&&!visited[w]){visited[w]=1;queue[qt++]=w;}}}
    }
    if(size==0) total+=8;
    else{
      total+=10*excess;
      if(comps>1) total+=comps-1;
      if(edges>size-1) total+=5*(edges-(size-1));
    }
  }
  return total;
}
void output(){
  FILE*f=fopen("/work/partition.txt","w");
  for(int c=0;c<2;c++){fprintf(f,"# color %d\n",c);for(int v=0;v<M;v++)if(col[v]==c)fprintf(f,"%d %d\n",v/Y,v%Y);}
  fclose(f);
}
int main(int argc,char**argv){
  build();double tl=argc>1?atof(argv[1]):10.0;rngstate=(argc>2?strtoull(argv[2],0,10):1)*2654435761ULL+1;
  struct timespec tt;clock_gettime(CLOCK_MONOTONIC,&tt);double t0=tt.tv_sec+1e-9*tt.tv_nsec;
  int bestpen=9999;
  while(1){double now=((struct timespec){0}).tv_sec;struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);now=(t.tv_sec-t0)+1e-9*t.tv_nsec;if(now>tl)break;
    // init balanced random
    for(int v=0;v<M;v++)col[v]=(v<M/2)?0:1;
    for(int i=M-1;i>0;i--){int j=rnd()%(i+1);unsigned char t=col[i];col[i]=col[j];col[j]=t;}
    int cur=penalty();
    double T=3.0;
    long iter=0;
    while(1){
      iter++;
      if((iter&1023)==0){struct timespec t2;clock_gettime(CLOCK_MONOTONIC,&t2);if((t2.tv_sec-t0)+1e-9*t2.tv_nsec>tl)break;}
      int v=rnd()%M; col[v]^=1; int np=penalty();
      int d=np-cur;
      if(d<=0 || rndd()<exp(-d/T)){cur=np; if(np==0){output();printf("FOUND pen0 time\n");return 0;}}
      else col[v]^=1;
      if(iter%20000==0){T*=0.995; if(T<0.05)T=0.05;}
    }
    if(cur<bestpen){bestpen=cur;printf("bestpen=%d\n",bestpen);}
  }
  printf("done bestpen=%d\n",bestpen);return 0;
}
