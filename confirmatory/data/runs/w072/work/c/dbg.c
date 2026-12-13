#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int cmp2(const void*a,const void*b){const int*p=a,*q=b; if(p[0]!=q[0])return p[0]-q[0]; return p[1]-q[1];}
int main(){
  int cur[7][2], tmp[7][2];
  int seen[8][7][2]; int nseen=0;
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int c2[7][2];
      for(int i=0;i<7;i++){ int x=cur[i][0], y=cur[i][1]; if(refl) x=-x; c2[i][0]=x;c2[i][1]=y; }
      int mx=1000,my=1000;
      for(int i=0;i<7;i++){ if(c2[i][0]<mx)mx=c2[i][0]; if(c2[i][1]<my)my=c2[i][1]; }
      for(int i=0;i<7;i++){c2[i][0]-=mx;c2[i][1]-=my;}
      qsort(c2,7,sizeof(c2[0]),cmp2);
      int dup=0;
      for(int s=0;s<nseen;s++){ int eq=1; for(int i=0;i<7;i++) if(seen[s][i][0]!=c2[i][0]||seen[s][i][1]!=c2[i][1]){eq=0;break;} if(eq){dup=1;break;} }
      if(!dup){ for(int i=0;i<7;i++){seen[nseen][i][0]=c2[i][0];seen[nseen][i][1]=c2[i][1];} nseen++; }
    }
    for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    for(int i=0;i<7;i++){ cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1]; }
  }
  for(int s=0;s<nseen;s++){ printf("ori %d:",s); for(int i=0;i<7;i++) printf(" (%d,%d)",seen[s][i][0],seen[s][i][1]); printf("\n"); }
  return 0;
}
