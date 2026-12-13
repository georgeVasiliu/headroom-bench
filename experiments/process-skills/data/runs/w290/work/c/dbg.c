#include <stdio.h>
#include <string.h>
#define NX 7
#define NY 8
#define NZ 9
#define N 504
static int adj[N][6];
static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
int main(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    int xx[6]={x,x,(x+1)%NX,(x+NX-1)%NX,x,x};
    int yy[6]={y,(y+1)%NY,y,y,y,(y+NY-1)%NY};
    int zz[6]={z,z,z,z,(z+1)%NZ,(z+NZ-1)%NZ};
    for(int i=0;i<6;i++) adj[v][k++]=idx(xx[i],yy[i],zz[i]);
  }
  for(int i=0;i<6;i++){int v=idx(2,2,2),w=adj[v][i];printf("%d %d %d\n",w/(NZ*NY),(w/NZ)%NY,w%NZ);}
  return 0;
}
