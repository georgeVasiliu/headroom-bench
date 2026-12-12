#include <stdio.h>
#include <string.h>
#define NX 7
#define NY 8
#define NZ 9
#define N 504
int nb[N][6]; int cnt[N]; unsigned char inS[N]; int path[N];
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }
int main(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z); nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z); nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ); nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
  int pat[3]={0,2,4};
  memset(cnt,0,sizeof(cnt)); memset(inS,0,sizeof(inS));
  int v=0,s=0; path[s++]=v; inS[v]=1; for(int i=0;i<6;i++) cnt[nb[v][i]]++;
  for(int t=0;;t++){
    int w=nb[v][pat[t%3]];
    if(inS[w]||cnt[w]!=1){ printf("break t=%d s=%d cntw=%d inS=%d\n",t,s,cnt[w],inS[w]);
      printf("v="); printf("%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);
      printf("w="); printf("%d %d %d\n",w/(NY*NZ),(w/NZ)%NY,w%NZ);
      break; }
    v=w; path[s++]=v; inS[v]=1; for(int i=0;i<6;i++) cnt[nb[v][i]]++;
  }
  return 0;
}
