#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int PIECE[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int shapes[8][7][2];int ns=0;
int main(){
  int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=PIECE[i][0];cur[i][1]=PIECE[i][1];}
  for(int t=0;t<4;t++){
    for(int refl=0;refl<2;refl++){
      int s[7][2];
      for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];if(refl)x=-x;s[i][0]=x;s[i][1]=y;}
      int mx=1<<30,my=1<<30;
      for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}
      for(int i=0;i<7;i++){s[i][0]-=mx;s[i][1]-=my;}
      int dup=0;
      for(int k=0;k<ns;k++){int same=1;for(int i=0;i<7&&same;i++){int f=0;for(int j=0;j<7;j++)if(shapes[k][j][0]==s[i][0]&&shapes[k][j][1]==s[i][1]){f=1;break;}if(!f)same=0;}if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){shapes[ns][i][0]=s[i][0];shapes[ns][i][1]=s[i][1];}ns++;}
    }
    int nxt[7][2];for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}memcpy(cur,nxt,sizeof(cur));
  }
  for(int k=0;k<ns;k++){printf("shape %d:",k);for(int i=0;i<7;i++)printf(" (%d,%d)",shapes[k][i][0],shapes[k][i][1]);printf("\n");}
}
