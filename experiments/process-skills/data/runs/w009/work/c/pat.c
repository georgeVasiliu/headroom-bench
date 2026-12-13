#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define DX 7
#define DY 8
#define DZ 9
#define N (DX*DY*DZ)
static int dim[3]={DX,DY,DZ};
static inline int vid(int x,int y,int z){return (x*DY+y)*DZ+z;}
static inline void dec(int v,int*c){c[0]=v/(DY*DZ);c[1]=(v/DZ)%DY;c[2]=v%DZ;}
static int nb[3][N][2];
static void build(){
 for(int v=0;v<N;v++){int c[3];dec(v,c);for(int k=0;k<3;k++){int t=c[k];c[k]=(t+1)%dim[k];nb[k][v][0]=vid(c[0],c[1],c[2]);c[k]=(t-1+dim[k])%dim[k];nb[k][v][1]=vid(c[0],c[1],c[2]);c[k]=t;}}
}
static char inpath[N];
static int run(const int*pat,int p,int phase,int verbose){
 memset(inpath,0,sizeof inpath);
 int c[3]={0,0,0}; int v=vid(0,0,0);
 inpath[v]=1; int len=1; int prev=-1;
 while(1){
  int ax=pat[(len-1+phase)%p];
  int c2[3]; dec(v,c2);
  int ok=-1;
  for(int d=0;d<2;d++){
   int w=nb[ax][v][d];
   if(inpath[w]) continue;
   // check chord: w's neighbors in path must be only v
   int bad=0;
   for(int k=0;k<3&&!bad;k++)for(int e=0;e<2;e++){int u=nb[k][w][e];if(u!=v&&inpath[u]){bad=1;break;}}
   if(!bad){ok=w;break;}
  }
  if(ok<0) break;
  prev=v; v=ok; inpath[v]=1; len++;
 }
 (void)prev;(void)c;
 return len;
}
int main(){
 build();
 int best=0,bp[16],bph=0,bper=0;
 for(int p=1;p<=8;p++){
  long tot=1; for(int i=0;i<p;i++)tot*=3;
  for(long m=0;m<tot;m++){
   int pat[16]; long t=m; for(int i=0;i<p;i++){pat[i]=t%3;t/=3;}
   // try all phases (rotations) and both starting positions? just phases
   for(int ph=0;ph<p;ph++){
    int L=run(pat,p,ph,0);
    if(L>best){best=L;bper=p;bph=ph;for(int i=0;i<p;i++)bp[i]=pat[i];}
   }
  }
 }
 printf("best periodic len=%d period=%d phase=%d pat=",best,bper,bph);
 for(int i=0;i<bper;i++)printf("%d",bp[i]);printf("\n");
 return 0;
}
