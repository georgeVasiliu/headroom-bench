#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int X,Y,nv;
int nbr[64][4],nnb[64];
int inS[64],deg[64],best;
int path[64],plen;
void rec(){
  if(plen>best) best=plen;
  // try extend from either end
  for(int side=0;side<2;side++){
    int e = side==0? path[plen-1] : path[0];
    for(int k=0;k<nnb[e];k++){
      int u=nbr[e][k];
      if(inS[u]||deg[u]!=1) continue;
      inS[u]=1; for(int j=0;j<nnb[u];j++) deg[nbr[u][j]]++;
      if(side==0){ path[plen++]=u; rec(); plen--; }
      else { memmove(&path[1],&path[0],plen*sizeof(int)); path[0]=u; plen++; rec(); plen--; memmove(&path[0],&path[1],plen*sizeof(int)); }
      inS[u]=0; for(int j=0;j<nnb[u];j++) deg[nbr[u][j]]--;
    }
  }
}
int main(int argc,char**argv){
  X=atoi(argv[1]);Y=atoi(argv[2]); nv=X*Y;
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++){
    int v=x*Y+y,nn=0;
    nbr[v][nn++]=(x+1)%X*Y+y; nbr[v][nn++]=(x-1+X)%X*Y+y;
    nbr[v][nn++]=x*Y+(y+1)%Y; nbr[v][nn++]=x*Y+(y-1+Y)%Y;
    nnb[v]=4;
  }
  best=0;
  for(int s=0;s<nv;s++){
    memset(inS,0,sizeof inS); memset(deg,0,sizeof deg);
    inS[s]=1; for(int j=0;j<nnb[s];j++) deg[nbr[s][j]]++;
    path[0]=s; plen=1; rec();
  }
  double bound=(2.0*nv-1)/3.0;
  printf("%dx%d nv=%d best=%d bound=%.2f\n",X,Y,nv,best,bound);
  return 0;
}
