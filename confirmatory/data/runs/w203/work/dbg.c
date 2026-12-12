#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int nx=7,ny=8,nz=9;
int nbr[504][6];
int id(int x,int y,int z){return (x*ny+y)*nz+z;}
int main(){
  for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++){
    int v=id(x,y,z); int k=0;
    nbr[v][k++]=id((x+1)%nx,y,z); nbr[v][k++]=id((x+nx-1)%nx,y,z);
    nbr[v][k++]=id(x,(y+1)%ny,z); nbr[v][k++]=id(x,(y+ny-1)%ny,z);
    nbr[v][k++]=id(x,y,(z+1)%nz); nbr[v][k++]=id(x,y,(z+nz-1)%nz);
  }
  int P[600][3],n=0; FILE*f=fopen("best.txt","r");
  while(fscanf(f,"%d %d %d",&P[n][0],&P[n][1],&P[n][2])==3) n++;
  fclose(f);
  printf("n=%d\n",n);
  for(int i=0;i+1<n;i++){
    int v=id(P[i][0],P[i][1],P[i][2]), w=id(P[i+1][0],P[i+1][1],P[i+1][2]);
    int ok=0; for(int k=0;k<6;k++) if(nbr[v][k]==w) ok=1;
    if(!ok) printf("break at %d: %d %d %d -> %d %d %d\n",i,P[i][0],P[i][1],P[i][2],P[i+1][0],P[i+1][1],P[i+1][2]);
  }
  return 0;
}
