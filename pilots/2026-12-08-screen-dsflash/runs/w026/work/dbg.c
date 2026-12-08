#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
static int nbr[NV][6];
static int pos[NV];
static unsigned long long rngs=1;
static inline unsigned rnd(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return (unsigned)rngs; }
static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static int okstep(int nv,int t){ if(pos[nv]>=0) return 0; for(int k=0;k<6;k++){int u=nbr[nv][k]; if(pos[u]>=0&&pos[u]!=t-1) return 0;} return 1;}
int main(){
 for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){int v=vid(x,y,z),c=0;
  nbr[v][c++]=vid((x+1)%NX,y,z);nbr[v][c++]=vid((x+NX-1)%NX,y,z);
  nbr[v][c++]=vid(x,(y+1)%NY,z);nbr[v][c++]=vid(x,(y+NY-1)%NY,z);
  nbr[v][c++]=vid(x,y,(z+1)%NZ);nbr[v][c++]=vid(x,y,(z+NZ-1)%NZ);}
 for(int it=0;it<2000;it++){
  for(int i=0;i<NV;i++)pos[i]=-1;
  int x=0,y=0,z=0,len=1; pos[vid(0,0,0)]=0;
  int *sx=malloc(NV*sizeof(int)),*sy=malloc(NV*sizeof(int)),*sz=malloc(NV*sizeof(int));
  sx[0]=sy[0]=sz[0]=0;
  for(int t=1;;t++){
   int cn=0,ci[3],cx[3],cy[3],cz[3];
   int a; int w;
   w=vid((x+1)%NX,y,z); if(okstep(w,t)){ci[cn]=w;cx[cn]=x+1;cy[cn]=y;cz[cn]=z;cn++;}
   w=vid(x,(y+1)%NY,z); if(okstep(w,t)){ci[cn]=w;cx[cn]=x;cy[cn]=y+1;cz[cn]=z;cn++;}
   w=vid(x,y,(z+1)%NZ); if(okstep(w,t)){ci[cn]=w;cx[cn]=x;cy[cn]=y;cz[cn]=z+1;cn++;}
   if(!cn)break;
   a=(cn==1)?0:rnd()%cn;
   x=cx[a];y=cy[a];z=cz[a]; pos[ci[a]]=t; sx[t]=x;sy[t]=y;sz[t]=z;len++;
  }
  int bad=0;
  for(int i=0;i<len&&!bad;i++)for(int j=i+1;j<len&&!bad;j++) if(vid(sx[i]%NX,sy[i]%NY,sz[i]%NZ)==vid(sx[j]%NX,sy[j]%NY,sz[j]%NZ)) {bad=1;printf("REP it%d %d %d\n",it,i,j);}
  if(bad){ printf("len %d\n",len); for(int i=0;i<len;i++) printf("%d %d %d %d\n",i,sx[i],sy[i],sz[i]); return 0;}
  free(sx);free(sy);free(sz);
 }
 printf("no rep\n"); return 0;
}
