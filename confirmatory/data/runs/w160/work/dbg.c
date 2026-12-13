#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NV 504
static int nb[NV][6];
static int idx(int x,int y,int z){return x*72+y*9+z;}
static void build(void){int x,y,z;for(x=0;x<7;x++)for(y=0;y<8;y++)for(z=0;z<9;z++){int v=idx(x,y,z),k=0;
nb[v][k++]=idx((x+1)%7,y,z);nb[v][k++]=idx((x+6)%7,y,z);nb[v][k++]=idx(x,(y+1)%8,z);
nb[v][k++]=idx(x,(y+7)%8,z);nb[v][k++]=idx(x,y,(z+1)%9);nb[v][k++]=idx(x,y,(z+8)%9);}}
int main(void){
  build();
  FILE*f=fopen("best.txt","r");
  int seq[NV],n=0,x,y,z;
  while(fscanf(f,"%d %d %d",&x,&y,&z)==3) seq[n++]=idx(x,y,z);
  printf("n=%d\n",n);
  for(int i=0;i<n;i++){
    if(i+1<n){int ok=0;for(int k=0;k<6;k++)if(nb[seq[i]][k]==seq[i+1])ok=1;if(!ok)printf("nonadj at %d\n",i);}
  }
  for(int i=0;i<n;i++)for(int k=0;k<6;k++){int u=nb[seq[i]][k];
    for(int j=0;j<n;j++) if(seq[j]==u && abs(j-i)!=1) {printf("chord %d %d (v %d %d %d and %d %d %d)\n",i,j,seq[i]/72,(seq[i]%72)/9,seq[i]%9,seq[j]/72,(seq[j]%72)/9,seq[j]%9);return 0;}
  }
  printf("OK\n");
  return 0;
}
