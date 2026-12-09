#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 504
int X=7,Y=8,Z=9;
int adj[N][6], deg[N];
static inline int id(int x,int y,int z){return (x*Y+y)*Z+z;}
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rint(int n){return (int)(rnd()%(unsigned long long)n);}
int inpath[N], adjcnt[N];
int path[N], plen, best[N], blen=0;
void addv(int v){inpath[v]=1;for(int i=0;i<6;i++)adjcnt[adj[v][i]]++;}
void remv(int v){inpath[v]=0;for(int i=0;i<6;i++)adjcnt[adj[v][i]]--;}
int main(int argc,char**argv){
  int iters = argc>1?atoi(argv[1]):10000;
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
    int v=id(x,y,z),d=0;
    int xs[3]={x,y,z};
    for(int k=0;k<3;k++){int dd=(k==0?X:(k==1?Y:Z));for(int s=-1;s<=1;s+=2){int w[3]={x,y,z};w[k]=(w[k]+s+dd)%dd;adj[v][d++]=id(w[0],w[1],w[2]);}}
    deg[v]=d;
  }
  int mode = argc>2?atoi(argv[2]):0;
  for(int it=0;it<iters;it++){
    memset(inpath,0,sizeof inpath);memset(adjcnt,0,sizeof adjcnt);
    plen=0;
    int v=rint(N);
    path[plen++]=v;addv(v);
    while(1){
      int e=path[plen-1];
      int cand[6],nc=0;
      for(int i=0;i<6;i++){int u=adj[e][i];if(!inpath[u]&&adjcnt[u]==1)cand[nc++]=u;}
      if(!nc)break;
      int pick=cand[0];
      if(mode==0){pick=cand[rint(nc)];}
      else{
        int bd=99;
        for(int i=0;i<nc;i++){int u=cand[i],f=0;for(int j=0;j<6;j++){int w=adj[u][j];if(!inpath[w]&&adjcnt[w]==0)f++;} if(f<bd){bd=f;pick=u;} }
        // random among ties
        int ties[6],nt=0;
        for(int i=0;i<nc;i++){int u=cand[i],f=0;for(int j=0;j<6;j++){int w=adj[u][j];if(!inpath[w]&&adjcnt[w]==0)f++;} if(f==bd)ties[nt++]=u;}
        pick=ties[rint(nt)];
      }
      path[plen++]=pick;addv(pick);
    }
    if(plen>blen){blen=plen;memcpy(best,path,sizeof(int)*plen);printf("it %d best %d\n",it,blen);}
  }
  FILE*f=fopen("best.txt","w");for(int i=0;i<blen;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(Y*Z),(v/Z)%Y,v%Z);}fclose(f);
  printf("final %d\n",blen);
  return 0;
}
