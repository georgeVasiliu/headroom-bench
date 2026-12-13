#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define X 7
#define Y 8
#define Z 9
#define N (X*Y*Z)
int adj[N][6];
static inline int idx(int x,int y,int z){return (x*Y+y)*Z+z;}
int inpath[N], adjcnt[N];
int path[N];
int best[N], bestlen=0;

unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}

void build(){
  int d;
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
    int v=idx(x,y,z),k=0;
    int xs[3]={x,y,z}; int dim[3]={X,Y,Z};
    for(d=0;d<3;d++){
      int w[3]={x,y,z}; w[d]=(w[d]+1)%dim[d]; adj[v][k++]=idx(w[0],w[1],w[2]);
      w[0]=x;w[1]=y;w[2]=z; w[d]=(w[d]-1+dim[d])%dim[d]; adj[v][k++]=idx(w[0],w[1],w[2]);
    }
  }
}

void addv(int v){inpath[v]=1; for(int k=0;k<6;k++)adjcnt[adj[v][k]]++;}
void remv(int v){inpath[v]=0; for(int k=0;k<6;k++)adjcnt[adj[v][k]]--;}

// onward options of w (not in path), assuming w adjacent to current endpoint (in path)
int onward(int w){
  int c=0;
  for(int k=0;k<6;k++){int u=adj[w][k]; if(!inpath[u]&&adjcnt[u]==0)c++;}
  return c;
}

int main(int argc,char**argv){
  build();
  long iters = argc>1?atol(argv[1]):100000;
  unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
  rngstate=seed*2654435761ULL+1;
  int cur[N], len;
  for(long it=0; it<iters; it++){
    memset(inpath,0,sizeof(inpath)); memset(adjcnt,0,sizeof(adjcnt));
    int start=rnd()%N;
    path[0]=start; len=1; addv(start);
    int head=0, tail=0; // path indices: we keep path[0..len-1] with two ends path[0], path[len-1]
    while(1){
      // candidates at head end path[0] and tail end path[len-1]
      int endsel=-1;
      int bestcand[6], nc=0, minon=1000;
      // examine both ends, gather all candidates with their onward; choose global min onward, random ties
      // head
      int e0=path[0], e1=path[len-1];
      int cands[12], candon[12], cn=0;
      for(int k=0;k<6;k++){int w=adj[e0][k]; if(!inpath[w]&&adjcnt[w]==1){cands[cn]=w;candon[cn]=onward(w);cn++;}}
      if(len>1){for(int k=0;k<6;k++){int w=adj[e1][k]; if(!inpath[w]&&adjcnt[w]==1){cands[cn]=w;candon[cn]=onward(w);cn++;}}}
      if(cn==0) break;
      // choose min onward, random among ties
      int mn=1000; for(int i=0;i<cn;i++) if(candon[i]<mn)mn=candon[i];
      int picks[12],pn=0; for(int i=0;i<cn;i++) if(candon[i]==mn)picks[pn++]=i;
      int pi=picks[rnd()%pn];
      int w=cands[pi];
      // determine which end it attaches to
      int athead=0; for(int k=0;k<6;k++) if(adj[e0][k]==w) athead=1;
      // Actually a w could attach to both ends? if e0,e1 adjacent to same w, that's a triangle-ish; w valid for both. handle.
      if(athead){
        // prepend
        for(int i=len;i>0;i--)path[i]=path[i-1];
        path[0]=w; len++; addv(w);
      } else {
        path[len]=w; len++; addv(w);
      }
    }
    if(len>bestlen){bestlen=len; memcpy(best,path,len*sizeof(int));
      // save
      FILE*f=fopen("/work/best.txt","w"); for(int i=0;i<len;i++){int v=best[i]; int z=v%Z; int y=(v/Z)%Y; int x=v/(Z*Y); fprintf(f,"%d %d %d\n",x,y,z);} fclose(f);
    }
  }
  printf("bestlen=%d\n",bestlen);
  return 0;
}
